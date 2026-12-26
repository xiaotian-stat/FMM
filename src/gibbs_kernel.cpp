#include <Rcpp.h>
#include "gibbs_core.h"
using namespace Rcpp;

struct RRNG {
  double normal() {return R::rnorm(0.0,1.0);}
  double uniform(){return R::runif(0.0,1.0);}
};

// B and C contain one coefficient vector per column; Rres has subjects in rows.
// All state passed by the caller is cloned so that inputs are not mutated.
// [[Rcpp::export]]
List gibbs_coeff_cpp(NumericMatrix Rres, NumericMatrix Xa, NumericMatrix Xd,
                    NumericMatrix Xc, NumericMatrix Qg, NumericMatrix Qc,
                    NumericVector eg, NumericVector ec, List norms,
                    NumericMatrix A, NumericMatrix D, NumericMatrix C,
                    NumericVector tau_a, NumericVector tau_d,
                    double lambda2_a, double lambda2_d, double sigma2,
                    int J, double nuisance_var) {
  const int n=Rres.nrow(), h=Rres.ncol(), p=Xa.ncol(), q=Xc.ncol();
  const int vg=Qg.ncol(), vc=Qc.ncol();
  NumericVector na=norms["a"], nd=norms["d"], nc=norms["c"];
  if(n<1 || h<1 || p<1 || vg<1 || vc<1 || J<1 || !(nuisance_var>0) ||
      Xa.nrow()!=n || Xd.nrow()!=n || Xd.ncol()!=p || Xc.nrow()!=n ||
      Qg.nrow()!=h || Qc.nrow()!=h || eg.size()!=vg || ec.size()!=vc ||
      A.nrow()!=vg || D.nrow()!=vg || A.ncol()!=p || D.ncol()!=p ||
      C.nrow()!=vc || C.ncol()!=q || tau_a.size()!=p || tau_d.size()!=p ||
      na.size()!=p || nd.size()!=p || nc.size()!=q) stop("Inconsistent Gibbs kernel dimensions");
  Rres=clone(Rres); A=clone(A); D=clone(D); C=clone(C);
  tau_a=clone(tau_a); tau_d=clone(tau_d);
  fmm::Workspace w(h); RRNG rng;
  for(int m=0;m<p;++m){
    if((m & 127)==0) checkUserInterrupt();
    double* a=A.begin()+static_cast<size_t>(m)*vg;
    double* d=D.begin()+static_cast<size_t>(m)*vg;
    fmm::update_group(Rres.begin(),n,h,Xa.begin()+static_cast<size_t>(m)*n,na[m],
                      Qg.begin(),eg.begin(),vg,a,1.0/tau_a[m],sigma2,J,w,rng);
    tau_a[m]=fmm::draw_tau2(a,vg,lambda2_a,sigma2,rng);
    fmm::update_group(Rres.begin(),n,h,Xd.begin()+static_cast<size_t>(m)*n,nd[m],
                      Qg.begin(),eg.begin(),vg,d,1.0/tau_d[m],sigma2,J,w,rng);
    tau_d[m]=fmm::draw_tau2(d,vg,lambda2_d,sigma2,rng);
  }
  for(int k=0;k<q;++k){
    fmm::update_group(Rres.begin(),n,h,Xc.begin()+static_cast<size_t>(k)*n,nc[k],
                      Qc.begin(),ec.begin(),vc,C.begin()+static_cast<size_t>(k)*vc,
                      1.0/nuisance_var,sigma2,J,w,rng);
  }
  return List::create(_["Rres"]=Rres,_["A"]=A,_["D"]=D,_["C"]=C,
                      _["tau_a"]=tau_a,_["tau_d"]=tau_d);
}
