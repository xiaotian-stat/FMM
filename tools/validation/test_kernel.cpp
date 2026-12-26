#include "../../src/gibbs_core.h"
#include <chrono>
#include <iostream>
#include <random>
#include <string>
#include <vector>

void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
void near(double a,double b,double tol,const char* msg){check(std::abs(a-b)<tol,msg);}
struct RNG {
  std::mt19937_64 gen{1234};
  std::normal_distribution<double> norm{0.,1.};
  std::uniform_real_distribution<double> unif{0.,1.};
  double normal(){return norm(gen);} double uniform(){return unif(gen);}
};
struct ZeroRNG { double normal(){return 0.;} double uniform(){return .5;} };

void test_scalar(){
  const int n=3,h=1,d=1,J=5;
  double x[]={-1,0,1}, Q[]={2}, eig[]={4}, b[]={.2}, R[]={-1,3,2};
  double R0[]={-1,3,2};
  const double ss=2,prec=2.,sigma=1.2;
  const double rhs=J*(2*(-R[0]+R[2])+ss*4*b[0]);
  const double mean=rhs/(J*ss*4+prec);
  fmm::Workspace w(h);ZeroRNG rng;
  fmm::update_group(R,n,h,x,ss,Q,eig,d,b,prec,sigma,J,w,rng);
  near(b[0],mean,1e-12,"Scalar posterior mean incorrect");
  for(int i=0;i<n;++i)near(R[i],R0[i]-x[i]*2*(mean-.2),1e-12,"Scalar residual invariant");
}
void test_functional(){
  const int n=4,h=3,d=2,J=2;
  double x[]={1,-1,0,1}; double Q[]={1,1,0, 1,-1,2}; // orthogonal columns
  double eig[]={2,6},R[]={2,4,6,8, 1,-3,5,2, 0,1,0,1};
  std::vector<double> old(R,R+n*h); double b[]={.1,.7}, b0[]={.1,.7};
  double expected[2];
  for(int j=0;j<d;++j){double rhs=0.;for(int k=0;k<h;++k)for(int i=0;i<n;++i)rhs+=Q[k+j*h]*x[i]*R[i+k*n];
    expected[j]=J*(rhs+3*eig[j]*b0[j])/(J*3*eig[j]+.4);}
  fmm::Workspace w(h);ZeroRNG rng;
  fmm::update_group(R,n,h,x,3,Q,eig,d,b,.4,1.1,J,w,rng);
  for(int j=0;j<d;++j)near(b[j],expected[j],1e-12,"Functional conditional mean incorrect");
  for(int k=0;k<h;++k)for(int i=0;i<n;++i){double delta=0.;for(int j=0;j<d;++j)delta+=Q[k+j*h]*(b[j]-b0[j]);
    near(R[i+k*n],old[i+k*n]-x[i]*delta,1e-12,"Functional residual invariant");}
}
void test_random_variance(){
  const int N=150000; RNG rng; fmm::Workspace w(1); double x[]={1,2},Q[]={3},eig[]={9};
  double tot=0,sq=0; const double var=2./(4*5*9+.3);
  for(int i=0;i<N;++i){double R[]={0.,0.}, b[]={0.};
    fmm::update_group(R,2,1,x,5,Q,eig,1,b,.3,2.,4,w,rng);tot+=b[0];sq+=b[0]*b[0];}
  near(tot/N,0.,.002,"Gaussian draw mean");near(sq/N-std::pow(tot/N,2),var,var*.03,"Gaussian draw variance");
}
void test_ig(){
  RNG rng; double b[]={1.2,.3,-.5}; const int d=3,N=200000;const double lambda2=2.1,sigma2=.8;
  double sum=0,ss=0;for(int i=0;i<N;++i){double u=1./fmm::draw_tau2(b,d,lambda2,sigma2,rng);sum+=u;ss+=u*u;}
  const double shape=d*lambda2,mu=std::sqrt(shape*sigma2/(1.2*1.2+.3*.3+.5*.5));
  near(sum/N,mu,mu*.015,"Inverse Gaussian mean mismatch");
  near(ss/N-std::pow(sum/N,2),mu*mu*mu/shape,mu*mu*mu/shape*.05,"Inverse Gaussian variance mismatch");
}
void benchmark(int n,int d){
  const int h=d,p=6000,J=10; RNG rng;
  std::vector<double> X(n*p),R(n*h),Q(h*d,0.),eig(d,15.0),b(p*d,0.),norm(p,0.);
  for(int j=0;j<d;++j)Q[j*h+j]=std::sqrt(eig[j]);
  for(int k=0;k<p;++k)for(int i=0;i<n;++i){double a=std::floor(3*rng.uniform())-1.;X[k*n+i]=a;norm[k]+=a*a;}
  std::fill(R.begin(),R.end(),1.); fmm::Workspace w(h);const int sweeps=25;
  auto start=std::chrono::steady_clock::now();
  for(int it=0;it<sweeps;++it)for(int k=0;k<p;++k)fmm::update_group(R.data(),n,h,X.data()+k*n,norm[k],Q.data(),eig.data(),d,b.data()+k*d,1.,.5,J,w,rng);
  auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  std::cout<<"Synthetic coefficient-only kernel: n="<<n<<", groups="<<p<<", d="<<d<<", "<<seconds/sweeps<<" s/sweep\n";
}
int main(){try{test_scalar();test_functional();test_random_variance();test_ig();std::cout<<"All standalone C++ kernel tests passed.\n";benchmark(100,5);benchmark(300,5);benchmark(100,1);benchmark(300,1);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
