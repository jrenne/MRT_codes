#include <RcppArmadillo.h>
#include <algorithm>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

namespace trend_y1 {
double choose(int n,int k) {double x=1;for(int i=1;i<=k;++i)x*=double(n-i+1)/i;return x;}
int key(int a,int b){return a+5*b;}
}

// Exact centered moments of S_t=(Y[t-1],z[t]-E[z]), unit gamma shape/scale.
// S[t+1]=(rho*S1+S2, phi*S2+eta), E[eta|S]=0. Conditional innovation
// cumulants are affine in S2. Each degree solves at most a 5x5 system.
// Observable: dt*Y[t]+dc*(Y[t]-Y[t-1]) = a*S1+b*S2.
// [[Rcpp::export]]
arma::mat trend_y1_gamma_cumulants_cpp(const arma::vec& rho,const arma::vec& phi,
 const arma::mat& theta,const arma::mat& dt,const arma::mat& dc,int order=4) {
  if(rho.n_elem!=4||phi.n_elem!=4||theta.n_rows!=4||theta.n_cols!=4||
     dt.n_rows!=4||dc.n_rows!=4||dt.n_cols!=dc.n_cols||order<2||order>4)
    stop("Invalid trend-Y1 cumulant dimensions");
  if(arma::any(rho<0)||arma::any(rho>=1)||arma::any(phi<0)||arma::any(phi>=1))
    stop("Nonstationary trend-Y1 parameters");
  arma::mat out(dt.n_cols,4,arma::fill::zeros);
  for(int j=0;j<4;++j) {
    const int y=j/2;const double r=rho(y),p=phi(j);
    const double b0=(1+p)/(1-p),b1=2*p,c0=2*(1+2*p)/(1-p),c1=6*p;
    const double d0=6*(1+3*p)/(1-p),d1=24*p;
    const double noise[5][3]={{1,0,0},{0,0,0},{b0,b1,0},{c0,c1,0},
      {d0+3*b0*b0,d1+6*b0*b1,3*b1*b1}};
    arma::vec moments(25,arma::fill::zeros);moments(0)=1;
    for(int degree=1;degree<=4;++degree) {
      arma::mat top(degree+1,degree+1,arma::fill::zeros);
      arma::vec rhs(degree+1,arma::fill::zeros);
      for(int a=0;a<=degree;++a) {
        const int b=degree-a;
        for(int l=0;l<=a;++l)for(int e=0;e<=b;++e) {
          if(e==1)continue;
          const double v=trend_y1::choose(a,l)*std::pow(r,l)*
            trend_y1::choose(b,e)*std::pow(p,b-e);
          for(int k=0;k<=2;++k)if(noise[e][k]!=0) {
            const int z=a-l+b-e+k;const double coef=v*noise[e][k];
            if(l+z==degree)top(a,l)+=coef;
            else rhs(a)+=coef*moments(trend_y1::key(l,z));
          }
        }
      }
      arma::vec solved=arma::solve(arma::eye(degree+1,degree+1)-top,rhs);
      if(!solved.is_finite())stop("Nonfinite trend-Y1 cumulants");
      for(int a=0;a<=degree;++a)moments(trend_y1::key(a,degree-a))=solved(a);
    }
    for(unsigned variable=0;variable<dt.n_cols;++variable) {
      const double A=(dt(y,variable)+dc(y,variable))*r-dc(y,variable);
      const double B=dt(y,variable)+dc(y,variable);
      double m2=0,total=0;
      for(int k=0;k<=2;++k)m2+=trend_y1::choose(2,k)*std::pow(A,k)*
        std::pow(B,2-k)*moments(trend_y1::key(k,2-k));
      for(int k=0;k<=order;++k)total+=trend_y1::choose(order,k)*std::pow(A,k)*
        std::pow(B,order-k)*moments(trend_y1::key(k,order-k));
      if(order==4)total-=3*m2*m2;
      out(variable,j)=total*std::pow(theta(y,j),order);
    }
  }
  return out;
}
