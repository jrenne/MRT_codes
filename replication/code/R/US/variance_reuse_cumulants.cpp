// Degree-four polynomial algebra, without modifying earlier models.
#include "variance_reuse_jet.hpp"
// [[Rcpp::depends(RcppArmadillo)]]
namespace variance_reuse {
using variance_reuse_jet::Exp;
using variance_reuse_jet::basis;
using variance_reuse_jet::product;
using variance_reuse_jet::derivative;

// Stationary CGF of (Delta V_k, G3, G4, z-Ez), per unit gamma shape.
// V_k,t=r V_k,t-1+(z_t-Ez); Gi,t=ri Gi,t-1+sqrt(gi*z_t)*ei,t.
// Gaussian shocks ei are mutually independent and independent of z.
arma::mat stationary(double r,double r3,double r4,double p,double g3,double g4) {
  const auto& b=basis();unsigned n=b.exp.size();double ez=1/(1-p);
  arma::vec one(n,arma::fill::zeros);one(b.at[0])=1;
  std::array<arma::vec,4> x;
  for(int k=0;k<4;++k) {
    x[k]=arma::vec(n,arma::fill::zeros);Exp e={{0,0,0,0}};e[k]=1;
    x[k](b.at[variance_reuse_jet::Basis::key(e)])=1;
  }
  arma::vec quadratic=.5*(g3*product(x[1],x[1])+g4*product(x[2],x[2]));
  arma::vec w=x[0]+x[3]+quadratic;
  arma::vec w2=product(w,w),w3=product(w2,w),w4=product(w2,w2);
  double c2=(1+p)/(1-p),c3=2*(1+2*p)/(1-p),c4=6*(1+3*p)/(1-p);
  arma::vec a=ez*quadratic+c2/2*w2+c3/6*w3+c4/24*w4;
  arma::vec nonlinear=p*(quadratic+w2+w3+w4);
  std::array<arma::vec,4> linear={{r*x[0],r3*x[1],r4*x[2],(p-1)*x[0]+p*x[3]}};
  std::array<std::array<arma::vec,5>,4> powers;
  for(int k=0;k<4;++k) {
    powers[k][0]=one;
    for(int d=1;d<=4;++d)powers[k][d]=product(powers[k][d-1],linear[k]);
  }
  arma::mat transform(n,n,arma::fill::zeros);
  for(unsigned col=0;col<n;++col) {
    arma::vec term=one;
    for(int k=0;k<4;++k)term=product(term,powers[k][b.exp[col][k]]);
    transform.col(col)=term;
  }
  arma::mat K(n,5,arma::fill::zeros);
  for(int d=2;d<=4;++d) {
    arma::vec rhs=a;
    if(d>=3)rhs+=product(nonlinear,transform*derivative(K.col(2),3));
    if(d>=4) {
      rhs+=.5*product(product(nonlinear,nonlinear),transform*derivative(derivative(K.col(2),3),3));
      rhs+=product(nonlinear,transform*derivative(K.col(3),3));
    }
    arma::uvec ids=arma::conv_to<arma::uvec>::from(b.degree[d]);
    arma::vec answer=arma::solve(arma::eye(ids.n_elem,ids.n_elem)-transform.submat(ids,ids),rhs.elem(ids));
    if(!answer.is_finite())Rcpp::stop("Nonfinite variance-reuse stationary cumulants.");
    for(unsigned i=0;i<ids.n_elem;++i)K(ids(i),d)=answer(i);
  }
  return K;
}

arma::vec multiply(const arma::vec& a,const arma::vec& b) {
  arma::vec out(5,arma::fill::zeros);
  for(unsigned i=0;i<5;++i)for(unsigned j=0;i+j<5;++j)out(i+j)+=a(i)*b(j);
  return out;
}

arma::vec quarterly(const arma::mat& K,double r,double r3,double r4,double p,
 double g3,double g4,double t,double w3,double w4,double dc3,double dc4) {
  arma::vec one(5,arma::fill::zeros),s(5,arma::fill::zeros);one(0)=1;s(1)=1;
  double q=.5*(g3*w3*w3+g4*w4*w4);
  arma::vec w=t*s;w(2)=q;
  arma::vec w2=multiply(w,w),w3j=multiply(w2,w),w4j=multiply(w2,w2);
  double c2=(1+p)/(1-p),c3=2*(1+2*p)/(1-p),c4=6*(1+3*p)/(1-p);
  arma::vec out=c2/2*w2+c3/6*w3j+c4/24*w4j;out(2)+=q/(1-p);
  std::array<arma::vec,4> args={{r*t*s,(r3*w3-dc3)*s,(r4*w4-dc4)*s,(p-1)*t*s+p*(w2+w3j+w4j)}};
  args[3](2)+=p*q;
  std::array<std::array<arma::vec,5>,4> powers;
  for(int k=0;k<4;++k) {
    powers[k][0]=one;
    for(int d=1;d<=4;++d)powers[k][d]=multiply(powers[k][d-1],args[k]);
  }
  const auto& b=basis();arma::vec coefficients=arma::sum(K,1);
  for(unsigned i=0;i<b.exp.size();++i)if(coefficients(i)!=0) {
    arma::vec term=one;
    for(int k=0;k<4;++k)term=multiply(term,powers[k][b.exp[i][k]]);
    out+=coefficients(i)*term;
  }
  return out;
}
}

// Exact per-unit-shape cumulants of quarterly inflation/growth for four
// reused variance drivers; Theta has its original upper two diagonal pairs.
// [[Rcpp::export]]
Rcpp::List variance_reuse_quarterly_cpp(const arma::vec& rho,const arma::vec& phi,
 const arma::mat& theta,const arma::mat& gamma1,const arma::mat& dt,const arma::mat& dc) {
  if(rho.n_elem!=4||phi.n_elem!=4||theta.n_rows!=4||theta.n_cols!=4||
    gamma1.n_rows!=4||gamma1.n_cols!=4)Rcpp::stop("Expected four macro factors and four gamma drivers.");
  if(arma::any(rho<0)||arma::any(rho>=1)||arma::any(phi<0)||arma::any(phi>=1)||
    arma::any(arma::vectorise(gamma1)<0))Rcpp::stop("Invalid variance-reuse parameters.");
  arma::mat variance(dt.n_cols,4),third(dt.n_cols,4),fourth(dt.n_cols,4);
  for(unsigned j=0;j<4;++j) {
    unsigned k=j/2;
    arma::mat K=variance_reuse::stationary(rho(k),rho(2),rho(3),phi(j),gamma1(j,2),gamma1(j,3));
    for(unsigned v=0;v<dt.n_cols;++v) {
      arma::vec a=variance_reuse::quarterly(K,rho(k),rho(2),rho(3),phi(j),
        gamma1(j,2),gamma1(j,3),dc(k,v)*theta(k,j),
        dt(2,v)+dc(2,v),dt(3,v)+dc(3,v),dc(2,v),dc(3,v));
      variance(v,j)=2*a(2);third(v,j)=6*a(3);fourth(v,j)=24*a(4);
    }
  }
  return Rcpp::List::create(Rcpp::_["variance"]=variance,Rcpp::_["third"]=third,Rcpp::_["fourth"]=fourth);
}
