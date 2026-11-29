#include <RcppArmadillo.h>
#include <array>
#include <algorithm>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
double ar2_choose(int n,int k){double a=1;for(int j=1;j<=k;++j)a*=double(n-j+1)/j;return a;}
int ar2_key(int a,int b,int c){return a+5*b+25*c;}

// Central moments of (U=Delta Y, V=lag Delta Y, Z=z-Ez), with
// U'=a1 U+a2 V+(p-1)Z+eta, V'=U, Z'=p Z+eta; unit gamma shape/scale.
// Degree-four closure uses at most a 15x15 linear system, no truncation.
// [[Rcpp::export]]
arma::vec ar2_gamma_increment_cumulants_cpp(double a1,double a2,double p) {
  if(!std::isfinite(a1+a2+p)||std::abs(a2)>=1||std::abs(a1)>=1-a2||p<0||p>=1)
    stop("Nonstationary AR2/gamma parameters");
  double b0=(1+p)/(1-p),b1=2*p,c0=2*(1+2*p)/(1-p),c1=6*p;
  double d0=6*(1+3*p)/(1-p),d1=24*p;
  double noise[5][3]={{1,0,0},{0,0,0},{b0,b1,0},{c0,c1,0},
    {d0+3*b0*b0,d1+6*b0*b1,3*b1*b1}};
  arma::vec moments(125,arma::fill::zeros);moments(0)=1;
  for(int degree=1;degree<=4;++degree) {
    std::vector<std::array<int,3>> exps;int index[125];std::fill(index,index+125,-1);
    for(int a=0;a<=degree;++a)for(int b=0;b<=degree-a;++b) {
      int c=degree-a-b;index[ar2_key(a,b,c)]=exps.size();exps.push_back({{a,b,c}});
    }
    int n=exps.size();arma::mat top(n,n,arma::fill::zeros);arma::vec rhs(n,arma::fill::zeros);
    for(int row=0;row<n;++row) {
      int a=exps[row][0],b=exps[row][1],c=exps[row][2];
      for(int i=0;i<=a;++i)for(int j=0;j<=c;++j) {
        int e=i+j;if(e==1)continue;
        for(int l1=0;l1<=a-i;++l1)for(int l2=0;l2<=a-i-l1;++l2) {
          int l3=a-i-l1-l2;
          double v=ar2_choose(a,i)*ar2_choose(c,j)*ar2_choose(a-i,l1)*ar2_choose(a-i-l1,l2)*
            std::pow(a1,l1)*std::pow(a2,l2)*std::pow(p-1,l3)*std::pow(p,c-j);
          for(int k=0;k<=2;++k)if(noise[e][k]!=0) {
            int x=l1+b,y=l2,z=l3+c-j+k,key=ar2_key(x,y,z);
            double coefficient=v*noise[e][k];
            if(x+y+z==degree)top(row,index[key])+=coefficient;
            else rhs(row)+=coefficient*moments(key);
          }
        }
      }
    }
    arma::vec result=arma::solve(arma::eye(n,n)-top,rhs);
    if(!result.is_finite())stop("Nonfinite AR2 gamma moments");
    for(int i=0;i<n;++i)moments(ar2_key(exps[i][0],exps[i][1],exps[i][2]))=result(i);
  }
  arma::vec out(3);out(0)=moments(ar2_key(2,0,0));out(1)=moments(ar2_key(3,0,0));
  out(2)=moments(ar2_key(4,0,0))-3*out(0)*out(0);return out;
}
