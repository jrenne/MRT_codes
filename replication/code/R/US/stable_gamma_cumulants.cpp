#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

double choose_small(unsigned n,unsigned k) {
  double out=1;
  for(unsigned j=1;j<=k;++j)out*=double(n-j+1)/j;
  return out;
}

// Exact stationary moments in scaled coordinates ((1-p)*U, (1-p)*(z-Ez)).
// U=Delta Y,
// Y_t=r Y_{t-1}+(z_t-Ez), and z is scalar gamma with nu=mu=1.
// U_t=r U_{t-1}+(p-1)(z_{t-1}-Ez)+eta_t. Working with U directly
// avoids subtracting nearly collinear level moments as p approaches one.
// Each degree requires a linear system of size at most five.
arma::vec stable_gamma_increment_cumulants_unit(double r,double p) {
  if(r<0||r>=1||p<0||p>=1)stop("Invalid stationary scalar persistence.");
  double gap=1-p;
  double b0=gap*(1+p),b1=2*p*gap;
  double c0=2*gap*gap*(1+2*p),c1=6*p*gap*gap;
  double d0=6*gap*gap*gap*(1+3*p),d1=24*p*gap*gap*gap;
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
    arma::vec solved(degree+1,arma::fill::zeros);
    for(unsigned a=0;a<=degree;++a) {
      unsigned b=degree-a;
      double tail=0;for(unsigned j=0;j<b;++j)tail+=std::pow(p,j);
      double ra=std::pow(r,a),denominator=(1-ra)+ra*gap*tail;
      double numerator=lower(a);
      for(unsigned ell=0;ell<a;++ell)numerator+=top(a,ell)*solved(ell);
      solved(a)=numerator/denominator;
    }
    if(!solved.is_finite())stop("Nonfinite scalar gamma moment solution.");
    for(unsigned a=0;a<=degree;++a)moments(a,degree-a)=solved(a);
  }
  arma::vec result(3);
  result(0)=moments(2,0)/std::pow(gap,2);result(1)=moments(3,0)/std::pow(gap,3);
  result(2)=(moments(4,0)-3*std::pow(moments(2,0),2))/std::pow(gap,4);
  return result;
}

// [[Rcpp::export]]
arma::vec stable_gamma_increment_cumulants_unit_cpp(double r,double p) {
  return stable_gamma_increment_cumulants_unit(r,p);
}

// Exact fourth-cumulant contributions to quarterly economic signals.
// Columns 1:4 are the independent gamma drivers of the two cyclical Y's;
// column 5 is their independent common-volatility Gaussian-mixture block.
// Gaussian constant innovation variances and observation errors add zero.
// [[Rcpp::export]]
arma::mat stable_quarterly_fourth_contributions_cpp(
 const arma::vec& rho_y,const arma::mat& theta,const arma::mat& delta_t,
 const arma::mat& delta_c,const arma::mat& gamma1,const arma::vec& nu,
 const arma::vec& mu,const arma::vec& rho_z) {
  unsigned variables=delta_c.n_cols;
  arma::mat answer(variables,5,arma::fill::zeros);
  for(unsigned k=0;k<4;++k) {
    unsigned y=k/2;
    double unit=stable_gamma_increment_cumulants_unit(rho_y(y),rho_z(k))(2);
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
