// Local C2 approximation to the historical state projection and penalty.
// The original filter in helpers/kalman_cpp.cpp is never overwritten.
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
using namespace Rcpp;
using namespace Eigen;

// For |x|>=eps, this is EXACTLY max(x,0). In the band it is
// eps*(1+t)^3*(3-t)/16, t=x/eps. Value, first and second derivatives
// match at both endpoints. The maximum value error is 3*eps/16.
static double positive_part(double x,double eps) {
  if(eps==0) return std::max(x,0.0);
  if(x<=-eps) return 0.0;
  if(x>=eps) return x;
  double t=x/eps;
  return eps*std::pow(1+t,3)*(3-t)/16;
}

// [[Rcpp::export]]
Rcpp::NumericVector smooth_positive_part(Rcpp::NumericVector x,double eps) {
  if(eps<0)stop("Negative smoothing width.");
  NumericVector y(x.size());
  for(int i=0;i<x.size();++i)y[i]=positive_part(x[i],eps);
  return y;
}

// [[Rcpp::export]]
Rcpp::List KF_smooth_cpp(const Eigen::MatrixXd& Y,const Rcpp::List& ss,
                        const Eigen::VectorXd& positive,const Eigen::VectorXd& width,
                        bool keep_states=false,bool stable_linear_algebra=false,
                        bool keep_covariances=false) {
  MatrixXd nu_t=ss["nu_t"],F=ss["H"],mu_t=ss["mu_t"],G=ss["G"],M=ss["M"];
  MatrixXd P=ss["Sigma_0"],W0=ss["rho_0"];VectorXd W=W0.col(0);
  List sigma=ss["N"];
  int n=as<int>(sigma["n"]),q=as<int>(sigma["q"]);
  MatrixXd Theta=sigma["Theta"],mu_z=sigma["mu.z"],Phi_z=sigma["Phi.z"];
  MatrixXd gz0=sigma["Gamma.z0"],gz1=sigma["Gamma.z1"];
  MatrixXd gy0=sigma["Gamma.Y0"],gy1=sigma["Gamma.Y1"];
  int T=Y.rows(),nw=G.cols(),no=G.rows();
  if(width.size()!=nw||positive.size()!=nw||width.minCoeff()<0)
    stop("Invalid projection widths.");
  VectorXd loglik(T),penalty(T),cycle_sums=VectorXd::Zero(2);
  VectorXi negative_count=VectorXi::Zero(nw),band_count=VectorXi::Zero(nw);
  VectorXd minimum_margin=VectorXd::Constant(nw,R_PosInf);
  MatrixXd updated=keep_states?MatrixXd::Zero(nw,T):MatrixXd(0,0);
  MatrixXd raw_updated=keep_states?MatrixXd::Zero(nw,T):MatrixXd(0,0);
  MatrixXd predicted_states=keep_covariances?MatrixXd::Zero(nw,T):MatrixXd(0,0);
  List predicted_covariances(keep_covariances?T:0),updated_covariances(keep_covariances?T:0);
  if(keep_covariances&&!keep_states)stop("Covariance output requires state output.");
  double max_change=0;
  for(int t=0;t<T;++t) {
    VectorXd z=W.segment(n,q);
    MatrixXd B=(gz0+gz1.transpose()*z).asDiagonal();
    MatrixXd Qy=Theta*B*Theta.transpose()+
      (gy0+gy1.transpose()*(mu_z+Phi_z*z)).asDiagonal().toDenseMatrix();
    MatrixXd Q=MatrixXd::Zero(nw,nw);
    Q.topLeftCorner(n,n)=Qy;Q.topRightCorner(n,q)=Theta*B;
    Q.bottomLeftCorner(q,n)=B*Theta.transpose();Q.bottomRightCorner(q,q)=B;
    VectorXd predicted=nu_t.row(t).transpose()+F*W;
    for(int i=0;i<nw;++i)if(positive[i]==1)
      predicted[i]=positive_part(predicted[i],width[i]);
    MatrixXd Pp=F*P*F.transpose()+Q;
    VectorXd observed_prediction=mu_t.row(t).transpose()+G*predicted;
    MatrixXd V=G*Pp*G.transpose()+M.row(t).array().square().matrix().asDiagonal().toDenseMatrix();
    std::vector<int> indices;
    for(int i=0;i<no;++i)if(std::isfinite(Y(t,i)))indices.push_back(i);
    int count=indices.size();VectorXd residual(count);MatrixXd Vm(count,count),Gm(count,nw);
    for(int i=0;i<count;++i) {
      int row=indices[i];residual[i]=Y(t,row)-observed_prediction[row];Gm.row(i)=G.row(row);
      for(int j=0;j<count;++j)Vm(i,j)=V(row,indices[j]);
    }
    MatrixXd K;double log_determinant,quadratic;
    if(stable_linear_algebra) {
      // Same Gaussian criterion, using a factorization rather than a matrix
      // inverse or a determinant. Only roundoff should differ from below.
      MatrixXd symmetric=(Vm+Vm.transpose())*.5;
      LLT<MatrixXd> factor(symmetric);
      if(factor.info()!=Success)stop("Predictive covariance is not positive definite.");
      MatrixXd lower=factor.matrixL();
      log_determinant=2*lower.diagonal().array().log().sum();
      quadratic=residual.dot(factor.solve(residual));
      K=factor.solve(Gm*Pp.transpose()).transpose();
    } else {
      double determinant=Vm.determinant();
      if(!std::isfinite(determinant)||determinant<=0||determinant>1e80)
        stop("Invalid predictive covariance in the smooth-filter trial.");
      MatrixXd inverse=Vm.inverse();K=Pp*Gm.transpose()*inverse;
      log_determinant=std::log(determinant);
      quadratic=(residual.transpose()*inverse*residual).value();
    }
    VectorXd raw=predicted+K*residual,up=raw;
    double penalty_t=0;
    for(int i=0;i<nw;++i)if(positive[i]==1) {
      if(raw[i]<0)negative_count[i]++;
      if(std::abs(raw[i])<width[i])band_count[i]++;
      minimum_margin[i]=std::min(minimum_margin[i],std::abs(raw[i]));
      double negative=positive_part(-raw[i],width[i]);
      penalty_t+=100000*negative*negative;
      up[i]=positive_part(raw[i],width[i]);
      max_change=std::max(max_change,std::abs(up[i]-std::max(raw[i],0.0)));
    }
    loglik[t]=-.5*(count*std::log(2*M_PI)+log_determinant+quadratic)-penalty_t;
    penalty[t]=penalty_t;
    for(int j=0;j<2;++j) {
      int row=no-2+j;cycle_sums[j]+=mu_t(t,row)+G.row(row).dot(up);
    }
    P=Pp-K*Gm*Pp;W=up;
    if(keep_states) {updated.col(t)=up;raw_updated.col(t)=raw;}
    if(keep_covariances) {
      predicted_states.col(t)=predicted;
      predicted_covariances[t]=Pp;updated_covariances[t]=P;
    }
  }
  return List::create(_["loglik"]=loglik.sum(),_["contributions"]=-loglik,
    _["penalty"]=penalty,_["cycle_means"]=cycle_sums/T,_["updated"]=updated,
    _["raw_updated"]=raw_updated,_["negative_count"]=negative_count,
    _["band_count"]=band_count,_["minimum_margin"]=minimum_margin,
    _["max_local_projection_change"]=max_change,
    _["predicted_states"]=predicted_states,_["predicted_covariances"]=predicted_covariances,
    _["updated_covariances"]=updated_covariances);
}
