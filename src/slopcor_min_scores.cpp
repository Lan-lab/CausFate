#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include <cmath>
using namespace Rcpp;
// [[Rcpp::export(rng = false)]]
NumericMatrix slopcor_min_scores(NumericMatrix r, double zero) {
  const int n = r.ncol();
  NumericMatrix out(n,n);
  for (int i=0; i<n; ++i)
    for (int j=i+1; j<n; ++j)
      out(i,j) = std::fabs(r(i,j));
  const int p=3;
  const char side='U';
  for(int i=0; i<n; ++i) {
    Rcpp::checkUserInterrupt();
    for (int j=i+1; j<n; ++j) for(int k=j+1;k<n;++k) {
      const int ix[3]={i,j,k};
      double q[9]={};
      for(int b=0;b<3;++b) for(int a=0;a<=b;++a) q[a+3*b]=r(ix[a],ix[b]);
      int status=0;
      F77_CALL(dpotrf)(&side,&p,q,&p,&status FCONE);
      if(status) stop("Non-positive-definite normalized 3-state submatrix");
      F77_CALL(dpotri)(&side,&p,q,&p,&status FCONE);
      if(status) stop("Singular normalized 3-state submatrix");
      for(int b=1;b<3;++b) for(int a=0;a<b;++a) {
        const double v=-q[a+3*b]/std::sqrt(q[a+3*a]*q[b+3*b]);
        const double f=(1-v)*(1+v);
        if (!std::isfinite(v) || f<=0 || 1/(q[a+3*a]*f)<=zero || 1/(q[b+3*b]*f)<=zero)
          stop("Invalid conditional residual variance");
        out(ix[a],ix[b])=std::min(out(ix[a],ix[b]),std::fabs(v));
      }
    }
  }
  for(int j=1;j<n;++j) for(int i=0;i<j;++i) {
    if(out(i,j)<=zero) out(i,j)=0;
    out(j,i)=out(i,j);
  }
  out.attr("dimnames")=r.attr("dimnames");
  return out;
}
