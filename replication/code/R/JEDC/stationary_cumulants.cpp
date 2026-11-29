#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

// Taylor coefficients in s through degree four, without factorials.
// There is no degree-zero term. Multiplication is exact at these degrees.
arma::mat jet_product(const arma::mat& x,const arma::mat& y) {
  arma::mat answer(x.n_rows,4,arma::fill::zeros);
  for(unsigned d=1;d<4;++d)
    for(unsigned a=0;a<d;++a)answer.col(d)+=x.col(a)%y.col(d-a-1);
  return answer;
}

// Compose the model's existing A_1 and B_1 affine log-MGF maps as Taylor jets.
// At the remote initial date, Y=0 and diagonal-gamma z has its exact stationary
// law. Increasing horizon gives stationary cumulants without numerical
// differentiation of an MGF and without enumerating a fourth-order tensor.
// [[Rcpp::export]]
arma::mat stationary_projected_cumulants_cpp(
 const arma::mat& phi_y,const arma::mat& theta,const arma::vec& gamma0,
 const arma::mat& gamma1,const arma::vec& nu,const arma::vec& mu,
 const arma::mat& phi,const arma::mat& loading,int horizon) {
  const unsigned n=phi_y.n_rows,q=nu.n_elem;
  arma::mat pz=arma::diagmat(mu)*phi.t();
  arma::vec zbar=arma::solve(arma::eye(q,q)-pz,mu%nu);
  arma::vec zscale=mu/(1-pz.diag()),center=theta*zbar;
  arma::mat result(loading.n_cols,4,arma::fill::zeros);
  for(unsigned j=0;j<loading.n_cols;++j) {
    arma::mat by(n,4,arma::fill::zeros),bz(q,4,arma::fill::zeros);
    by.col(0)=loading.col(j).head(n);bz.col(0)=loading.col(j).tail(q);
    arma::rowvec accumulated(4,arma::fill::zeros);
    for(int t=0;t<horizon;++t) {
      arma::mat by2=jet_product(by,by);
      arma::mat v=bz+theta.t()*by+.5*gamma1*by2;
      v.each_col()%=mu;
      arma::mat v2=jet_product(v,v),v3=jet_product(v2,v),v4=jet_product(v2,v2);
      accumulated+=nu.t()*(v+.5*v2+v3/3+v4/4)-center.t()*by+.5*gamma0.t()*by2;
      by=phi_y.t()*by;
      bz=phi*(v+v2+v3+v4);
    }
    // Diagonal-gamma stationary terminal transform, independent across z.
    arma::mat terminal=bz;terminal.each_col()%=zscale;
    arma::mat t2=jet_product(terminal,terminal),t3=jet_product(t2,terminal),t4=jet_product(t2,t2);
    accumulated+=nu.t()*(terminal+.5*t2+t3/3+t4/4);
    accumulated(1)*=2;accumulated(2)*=6;accumulated(3)*=24;
    result.row(j)=accumulated;
  }
  return result;
}

double choose_small(unsigned n,unsigned k) {
  double out=1;
  for(unsigned j=1;j<=k;++j)out*=double(n-j+1)/j;
  return out;
}

// Exact stationary moments of (U,z-Ez), where U=Delta Y,
// Y_t=r Y_{t-1}+(z_t-Ez), and z is scalar gamma with nu=mu=1.
// U_t=r U_{t-1}+(p-1)(z_{t-1}-Ez)+eta_t. Working with U directly
// avoids subtracting nearly collinear level moments as p approaches one.
// Each degree requires a linear system of size at most five.
arma::vec gamma_increment_cumulants_unit(double r,double p) {
  if(r<0||r>=1||p<0||p>=1)stop("Invalid stationary scalar persistence.");
  double b0=(1+p)/(1-p),b1=2*p;
  double c0=2*(1+2*p)/(1-p),c1=6*p;
  double d0=6*(1+3*p)/(1-p),d1=24*p;
  double innovation[5][3]={{1,0,0},{0,0,0},{b0,b1,0},
    {c0,c1,0},{d0+3*b0*b0,d1+6*b0*b1,3*b1*b1}};
  arma::mat moments(5,5,arma::fill::zeros);moments(0,0)=1;
  for(unsigned degree=1;degree<=4;++degree) {
    arma::mat top(degree+1,degree+1,arma::fill::zeros);
    arma::vec lower(degree+1,arma::fill::zeros);
    for(unsigned a=0;a<=degree;++a) {
      unsigned b=degree-a;
      for(unsigned i=0;i<=a;++i)for(unsigned j=0;j<=b;++j) {
        unsigned e=i+j;
        if(e==1)continue;
        for(unsigned ell=0;ell<=a-i;++ell)for(unsigned k=0;k<=2;++k) {
          if(innovation[e][k]==0)continue;
          unsigned zpower=a-i-ell+b-j+k;
          double coefficient=choose_small(a,i)*choose_small(b,j)*choose_small(a-i,ell)*
            std::pow(r,ell)*std::pow(p-1,a-i-ell)*std::pow(p,b-j)*innovation[e][k];
          if(ell+zpower==degree)top(a,ell)+=coefficient;
          else lower(a)+=coefficient*moments(ell,zpower);
        }
      }
    }
    arma::vec solved=arma::solve(arma::eye(degree+1,degree+1)-top,lower);
    if(!solved.is_finite())stop("Nonfinite scalar gamma moment solution.");
    for(unsigned a=0;a<=degree;++a)moments(a,degree-a)=solved(a);
  }
  arma::vec result(3);
  result(0)=moments(2,0);result(1)=moments(3,0);
  result(2)=moments(4,0)-3*std::pow(moments(2,0),2);
  return result;
}

// [[Rcpp::export]]
arma::vec gamma_increment_cumulants_unit_cpp(double r,double p) {
  return gamma_increment_cumulants_unit(r,p);
}

// Exact fourth-cumulant contributions to quarterly economic signals.
// Columns 1:4 are the independent gamma drivers of the two cyclical Y's;
// column 5 is their independent common-volatility Gaussian-mixture block.
// Gaussian constant innovation variances and observation errors add zero.
// [[Rcpp::export]]
arma::mat quarterly_fourth_contributions_cpp(
 const arma::vec& rho_y,const arma::mat& theta,const arma::mat& delta_t,
 const arma::mat& delta_c,const arma::mat& gamma1,const arma::vec& nu,
 const arma::vec& mu,const arma::vec& rho_z) {
  unsigned variables=delta_c.n_cols;
  arma::mat answer(variables,5,arma::fill::zeros);
  for(unsigned k=0;k<4;++k) {
    unsigned y=k/2;
    double unit=gamma_increment_cumulants_unit(rho_y(y),rho_z(k))(2);
    for(unsigned v=0;v<variables;++v)
      answer(v,k)=unit*nu(k)*std::pow(theta(y,k)*mu(k)*delta_c(y,v),4);
  }
  double p=rho_z(4),zvariance=nu(4)*std::pow(mu(4)/(1-p),2);
  for(unsigned v=0;v<variables;++v) {
    double w0=0,a[2],tail[2];
    for(unsigned j=0;j<2;++j) {
      unsigned y=j+2;
      double first=delta_t(y,v)+delta_c(y,v);
      double subsequent=first*rho_y(y)-delta_c(y,v);
      a[j]=rho_y(y)*rho_y(y);
      w0+=gamma1(4,y)*first*first;
      tail[j]=gamma1(4,y)*subsequent*subsequent;
    }
    double sum=w0*w0;
    for(unsigned j=0;j<2;++j) {
      sum+=2*w0*tail[j]*p/(1-a[j]*p);
      for(unsigned k=0;k<2;++k)
        sum+=tail[j]*tail[k]/(1-a[j]*a[k])*
          (1+a[j]*p/(1-a[j]*p)+a[k]*p/(1-a[k]*p));
    }
    answer(v,4)=3*zvariance*sum;
  }
  return answer;
}
