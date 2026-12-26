"""Independent algebra checks; no manuscript data or R runtime required."""
import numpy as np
from itertools import combinations
rng = np.random.default_rng(120)
n, J, K, p, d, q = 9, 4, 15, 7, 5, 3
Y = rng.normal(size=(n, J, K))
Ybar = Y.mean(axis=1)
D = np.array([Y[i,j]-Y[i,k] for i in range(n) for j,k in combinations(range(J),2)])
Gw_reference = np.cov(D, rowvar=False)/2
U = (Y-Ybar[:,None,:]).reshape(-1,K)
sumdiff = np.einsum('j,ijk->k', J+1-2*np.arange(1,J+1),Y)
Gw_fast = (J*U.T@U - np.outer(sumdiff,sumdiff)/len(D))/(2*(len(D)-1))
np.testing.assert_allclose(Gw_fast,Gw_reference,rtol=1e-12,atol=1e-12)
print('PASS: exact pooled pair-difference covariance identity')
B = rng.normal(size=(K,d)); C = rng.normal(size=(K,q)); x = rng.normal(size=n)
e,V = np.linalg.eigh(B.T@B); Brot=B@V
H,_ = np.linalg.qr(np.column_stack((Brot,C)), mode='reduced'); Q=H.T@Brot
b0 = rng.normal(size=d); tau=.7; sigma2=.6
# Residual already excludes candidate's current fitted effect.
Rminus = rng.normal(size=(n,J,K)); R = Rminus - (x[:,None]* (Brot@b0)[None,:])[:,None,:]
RmeanH=R.mean(axis=1)@H
right = J*(Q.T@(RmeanH.T@x)+(x@x)*e*b0)
mean_fast=right/(J*(x@x)*e+1/tau); var_fast=sigma2/(J*(x@x)*e+1/tau)
# Full stacked design with the original spline basis.
W = np.concatenate([xi*B for xi in np.repeat(x,J)],axis=0)
P=W.T@W+np.eye(d)/tau
mu_full=np.linalg.solve(P,W.T@Rminus.reshape(-1))
np.testing.assert_allclose(V@mean_fast,mu_full,rtol=1e-11,atol=1e-11)
np.testing.assert_allclose(V@np.diag(var_fast)@V.T,sigma2*np.linalg.inv(P),rtol=1e-11,atol=1e-11)
print('PASS: reduced-space conditional mean/covariance match full-design Gaussian posterior')
Psi,_ = np.linalg.qr(rng.normal(size=(K,4)), mode='reduced'); lam=np.array([.2,.4,.6,.8]); sig=.3
W = np.eye(K)/np.sqrt(sig)+(Psi*(1/np.sqrt(lam+sig)-1/np.sqrt(sig)))@Psi.T
Cov=Psi@np.diag(lam)@Psi.T+sig*np.eye(K)
np.testing.assert_allclose(W@W,np.linalg.inv(Cov),rtol=1e-12,atol=1e-12)
print('PASS: marginal whitening equals inverse random-effect covariance')
