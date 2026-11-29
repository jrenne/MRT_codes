#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
using namespace Eigen;
MatrixXd poly_product(const MatrixXd& a,const MatrixXd& b) {
  MatrixXd out=MatrixXd::Zero(a.rows(),4);
  for(int i=0;i<4;i++)for(int j=0;i+j+1<4;j++)
    out.col(i+j+1).array()+=a.col(i).array()*b.col(j).array();
  return out;
}
// Truncated CGF power series for the retained constant-Gaussian-variance model.
// [[Rcpp::export]]
List retained_calendar_fourth(List m,VectorXd gamma,VectorXd weights) {
  int n=m["n"],q=m["q"];
  MatrixXd F=m["Phi.Y"],Theta=m["Theta"],phi=m["phi"],PhiZ=m["Phi.z"];
  VectorXd mu=m["mu"],nu=m["nu"],muZ=m["mu.z"],gy=m["Gamma.Y0"];
  VectorXd zbar=(MatrixXd::Identity(q,q)-PhiZ).partialPivLu().solve(muZ);
  VectorXd center=-Theta*zbar;
  MatrixXd y=MatrixXd::Zero(n,4),z=MatrixXd::Zero(q,4);
  RowVectorXd a=RowVectorXd::Zero(4);
  for(int s=weights.size()-1;s>=0;s--) {
    y.col(0)+=weights[s]*gamma.head(n);
    z.col(0)+=weights[s]*gamma.tail(q);
    MatrixXd w=Theta.transpose()*y+z;
    for(int j=0;j<q;j++)w.row(j)*=mu[j];
    MatrixXd w2=poly_product(w,w),w3=poly_product(w2,w),w4=poly_product(w3,w);
    a+=center.transpose()*y+.5*gy.transpose()*poly_product(y,y)+
      nu.transpose()*(w+w2/2+w3/3+w4/4);
    y=F.transpose()*y;
    z=phi*(w+w2+w3+w4);
  }
  MatrixXd B(n+q,4);B.topRows(n)=y;B.bottomRows(q)=z;
  VectorXd factorial(4);factorial<<1,2,6,24;
  for(int j=0;j<4;j++){a[j]*=factorial[j];B.col(j)*=factorial[j];}
  return List::create(Named("intercepts")=a,Named("loadings")=B);
}
