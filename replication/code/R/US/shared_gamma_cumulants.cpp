#include <RcppArmadillo.h>
#include <array>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

// Exact stationary CGF coefficients through degree four. For one centered
// unit-shape gamma driver, S=(Delta V_k, V_3[-1], V_4[-1], z-Ez).
// S_t=A S_{t-1}+b eta_t, b=(1,0,0,1). Conditional cumulants of eta are
// affine in z[-1]. Each degree solves at most a 35 x 35 linear system.
namespace shared_gamma {
using Exp=std::array<int,4>;
struct Basis {
  std::vector<Exp> exp;
  std::array<int,625> at;
  std::array<std::vector<arma::uword>,5> degree;
  static int key(const Exp& e){return e[0]+5*e[1]+25*e[2]+125*e[3];}
  Basis() {
    at.fill(-1);
    for(int d=0;d<=4;++d)for(int a=0;a<=d;++a)for(int b=0;b<=d-a;++b)
      for(int c=0;c<=d-a-b;++c) {
        Exp e={{a,b,c,d-a-b-c}};int i=exp.size();exp.push_back(e);
        at[key(e)]=i;degree[d].push_back(i);
      }
  }
};
const Basis& basis(){static const Basis b;return b;}
arma::vec product(const arma::vec& x,const arma::vec& y) {
  const Basis& b=basis();arma::vec z(b.exp.size(),arma::fill::zeros);
  for(unsigned i=0;i<x.n_elem;++i)if(x(i)!=0)
    for(unsigned j=0;j<y.n_elem;++j)if(y(j)!=0) {
      Exp e;int d=0;for(int k=0;k<4;++k){e[k]=b.exp[i][k]+b.exp[j][k];d+=e[k];}
      if(d<=4)z(b.at[Basis::key(e)])+=x(i)*y(j);
    }
  return z;
}
arma::vec derivative(const arma::vec& x,int coordinate) {
  const Basis& b=basis();arma::vec y(x.n_elem,arma::fill::zeros);
  for(unsigned i=0;i<x.n_elem;++i)if(b.exp[i][coordinate]>0&&x(i)!=0) {
    Exp e=b.exp[i];int power=e[coordinate]--;y(b.at[Basis::key(e)])+=power*x(i);
  }
  return y;
}
arma::mat stationary_cgf(double r,double r3,double r4,double p) {
  const Basis& b=basis();unsigned n=b.exp.size();
  arma::vec one(n,arma::fill::zeros);one(b.at[0])=1;
  arma::vec linear(n,arma::fill::zeros),noise(n,arma::fill::zeros);
  for(int k=0;k<4;++k) {
    Exp e={{0,0,0,0}};e[k]=1;int at=b.at[Basis::key(e)];
    linear(at)=k==0?p-1:(k==3?p:1);
    noise(at)=(k==0||k==3)?1:0;
  }
  std::array<arma::vec,5> lp,np;lp[0]=np[0]=one;
  for(int k=1;k<=4;++k){lp[k]=product(lp[k-1],linear);np[k]=product(np[k-1],noise);}
  arma::mat transform(n,n,arma::fill::zeros);
  const double rho[3]={r,r3,r4};
  for(unsigned col=0;col<n;++col) {
    const Exp& a=b.exp[col];double multiplier=1;
    for(int k=0;k<3;++k)multiplier*=std::pow(rho[k],a[k]);
    for(unsigned row=0;row<n;++row)if(lp[a[3]](row)!=0) {
      Exp e=b.exp[row];for(int k=0;k<3;++k)e[k]+=a[k];
      transform(b.at[Basis::key(e)],col)+=multiplier*lp[a[3]](row);
    }
  }
  arma::mat K(n,5,arma::fill::zeros);
  double c2=(1+p)/(1-p),c3=2*(1+2*p)/(1-p),c4=6*(1+3*p)/(1-p);
  for(int d=2;d<=4;++d) {
    arma::vec rhs=(d==2?c2/2:(d==3?c3/6:c4/24))*np[d];
    if(d==3)rhs+=p*product(np[2],transform*derivative(K.col(2),3));
    if(d==4) {
      rhs+=p*product(np[3],transform*derivative(K.col(2),3));
      arma::vec second=derivative(derivative(K.col(2),3),3);
      rhs+=.5*p*p*second(b.at[0])*np[4];
      rhs+=p*product(np[2],transform*derivative(K.col(3),3));
    }
    arma::uvec ids=arma::conv_to<arma::uvec>::from(b.degree[d]);
    arma::mat system=arma::eye(ids.n_elem,ids.n_elem)-transform.submat(ids,ids);
    arma::vec solved=arma::solve(system,rhs.elem(ids));
    if(!solved.is_finite())stop("Nonfinite shared-gamma cumulants.");
    for(unsigned i=0;i<ids.n_elem;++i)K(ids(i),d)=solved(i);
  }
  return K;
}
double projected(const arma::vec& coefficients,const arma::vec& loading,int degree) {
  const Basis& b=basis();double total=0;
  for(arma::uword i:b.degree[degree]) {
    double value=coefficients(i);
    for(int k=0;k<4;++k)value*=std::pow(loading(k),b.exp[i][k]);
    total+=value;
  }
  return total*(degree==2?2:(degree==3?6:24));
}
}

// Each returned column is a driver's contribution per unit gamma shape nu_j.
// Gaussian constant innovations are excluded (their third/fourth cumulants vanish).
// [[Rcpp::export]]
Rcpp::List shared_gamma_quarterly_cumulants_cpp(const arma::vec& rho,
 const arma::vec& phi,const arma::mat& theta,const arma::mat& dt,const arma::mat& dc) {
  if(rho.n_elem!=4||phi.n_elem!=4||theta.n_rows!=4||theta.n_cols!=4)
    stop("Shared-gamma dimensions must be four factors and four drivers.");
  if(arma::any(rho<0)||arma::any(rho>=1)||arma::any(phi<0)||arma::any(phi>=1))
    stop("Nonstationary shared-gamma persistence.");
  arma::mat v(dt.n_cols,4),third(dt.n_cols,4),fourth(dt.n_cols,4);
  for(unsigned j=0;j<4;++j) {
    unsigned k=j/2;
    arma::mat K=shared_gamma::stationary_cgf(rho(k),rho(2),rho(3),phi(j));
    for(unsigned variable=0;variable<dt.n_cols;++variable) {
      arma::vec load(4);
      load(0)=dc(k,variable)*theta(k,j);
      load(1)=theta(2,j)*(dt(2,variable)*rho(2)+dc(2,variable)*(rho(2)-1));
      load(2)=theta(3,j)*(dt(3,variable)*rho(3)+dc(3,variable)*(rho(3)-1));
      load(3)=theta(2,j)*(dt(2,variable)+dc(2,variable))+
              theta(3,j)*(dt(3,variable)+dc(3,variable));
      v(variable,j)=shared_gamma::projected(K.col(2),load,2);
      third(variable,j)=shared_gamma::projected(K.col(3),load,3);
      fourth(variable,j)=shared_gamma::projected(K.col(4),load,4);
    }
  }
  return Rcpp::List::create(_["variance"]=v,_["third"]=third,_["fourth"]=fourth);
}
