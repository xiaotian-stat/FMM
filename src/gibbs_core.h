#ifndef FMM_GIBBS_CORE_HPP
#define FMM_GIBBS_CORE_HPP

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fmm {
// Column-major matrices. Q is h by d, residual is n by h.
// Q'Q is diagonal with entries eigenvalues; b is the rotated coefficient.
// Residual is the subject-mean residual projected onto the joint orthonormal basis.
struct Workspace {
  std::vector<double> xtR, delta;
  explicit Workspace(int h): xtR(h), delta(h) {}
};

template<class RNG>
void update_group(double* residual, int n, int h, const double* x, double xnorm2,
                  const double* Q, const double* eigenvalues, int d,
                  double* b, double prior_precision, double sigma2, int visits,
                  Workspace& w, RNG& rng) {
  if (!(prior_precision > 0 && sigma2 > 0 && visits > 0))
    throw std::runtime_error("Invalid variance or visit count in group update");
  std::fill(w.delta.begin(), w.delta.end(), 0.0);
  for (int k=0; k<h; ++k) {
    const double* r = residual + static_cast<size_t>(k)*n;
    double dot=0.0;
    for (int i=0; i<n; ++i) dot += x[i]*r[i];
    w.xtR[k]=dot;
  }
  for (int j=0; j<d; ++j) {
    const double* q=Q+static_cast<size_t>(j)*h;
    double rhs=0.0;
    for (int k=0; k<h; ++k) rhs += q[k]*w.xtR[k];
    const double g=visits*xnorm2*eigenvalues[j];
    const double precision=g+prior_precision;
    const double old=b[j];
    const double mean=(visits*rhs+g*old)/precision;
    const double draw=mean+std::sqrt(sigma2/precision)*rng.normal();
    if (!std::isfinite(draw)) throw std::runtime_error("Non-finite coefficient draw");
    b[j]=draw;
    for (int k=0; k<h; ++k) w.delta[k]+=q[k]*(draw-old);
  }
  for (int k=0; k<h; ++k) {
    double* r=residual+static_cast<size_t>(k)*n;
    const double delta=w.delta[k];
    for (int i=0; i<n; ++i) r[i]-=x[i]*delta;
  }
}

// Draw tau^2 by sampling 1/tau^2 ~ inverse Gaussian(mean, shape).
// Bayesian group LASSO parameterization: shape=v*lambda^2 and
// mean=sqrt(v*lambda^2*sigma^2 / ||b||^2). Michael–Schucany–Haas sampler.
// The rationalized expression avoids subtractive cancellation.
template<class RNG>
double draw_tau2(const double* b, int d, double lambda2, double sigma2, RNG& rng) {
  double ss=0.0;
  for(int j=0;j<d;++j) ss+=b[j]*b[j];
  const double shape=d*lambda2;
  if (!(shape>0 && sigma2>0 && std::isfinite(ss)))
    throw std::runtime_error("Invalid Bayesian group LASSO scale");
  const double mu=std::sqrt(shape*sigma2/std::max(ss,1e-280));
  const double z=rng.normal();
  const double a=mu*z*z/(2.0*shape);
  const double denom=1.0+a+std::sqrt(a)*std::sqrt(a+2.0);
  const double x=mu/denom;
  const double tau2=(rng.uniform() <= 1.0/(1.0+1.0/denom)) ? 1.0/x : x/(mu*mu);
  if (!(tau2>0 && std::isfinite(tau2)))
    throw std::runtime_error("Non-finite Bayesian group LASSO local scale");
  return tau2;
}
} // namespace fmm
#endif
