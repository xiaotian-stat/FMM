library(FMM)
set.seed(142)
n <- 12L; J <- 3L; K <- 12L; p <- 12L
X <- matrix(sample(c("AA","Aa","aa"), n*p,replace=TRUE),n,p)
colnames(X)<-paste0("Marker_",1:p)
Xc <- matrix(rnorm(n),n,1)
z <- FMM:::encode_genotypes(X)
grid <- seq_len(K)/K
mu <- tcrossprod(z$a[,1],2*cos(2*pi*grid)) + tcrossprod(z$d[,2],1+grid) + tcrossprod(Xc[,1],grid)
Y <- mu[rep(seq_len(n),each=J),] + matrix(rnorm(n*J*K),n*J,K)*.3
# Test exact pair-difference covariance identity on the synthetic data.
pairs <- do.call(rbind,lapply(seq_len(n),function(i){ij <- combn(seq_len(J),2); Y[(i-1)*J+ij[1,],,drop=FALSE]-Y[(i-1)*J+ij[2,],,drop=FALSE]}))
stopifnot(isTRUE(all.equal(FMM:::within_pair_cov(Y,n,J),cov(pairs)/2,tolerance=1e-12)))
prep <- prepare_fmm(Y,X,Xc,v=5,basis_mode="archived")
for(mode in c("functional","scalar_genetic","scalar_all")){
  fit <- fit_fmm(prep,mode,burnin=10,draws=15,seed=54,track_markers=1:2)
  sel <- select_markers(fit,prep,max_markers=6)
  pred <- predict_fmm(fit,X,Xc,sel$selected)
  stopifnot(all(is.finite(fit$trace)),all(is.finite(pred)),nrow(fit$A)==p,ncol(fit$A)==K)
  stopifnot(identical(sel$selected,sel$rank[seq_len(sel$k)]))
  if(mode!="functional") stopifnot(fit$dg==1L, max(abs(fit$A-fit$A[,1]))<1e-10)
  if(mode=="scalar_all") stopifnot(fit$dc==1L)
  stopifnot(nrow(credible_bands(fit,1))==K)
  stopifnot(all(is.finite(selection_metrics(sel$selected,sel$score,c(1,2)))))
  legacy <- select_markers(fit,prep,max_markers=6,criterion="legacy",score="basis")
  stopifnot(identical(legacy$selected,legacy$rank[seq_len(legacy$k)]))
  cat(mode,": passed; selected ",sel$k," markers\n",sep="")
}
cat("R end-to-end synthetic smoke tests passed. These are not manuscript simulation results.\n")

# Legacy calling form, sorted integer marker IDs and original CI layout.
set.seed(42)
m <- MFGWAS(Y, X, Xc, afterburnin=12, burnin=4, keep_draws=TRUE)
s <- selectSNP(m,Y,X,Xc,afterburnin=12)
ci <- CI(m,afterburnin=12)
cq <- CI(m,p=p,afterburnin=12,method="quantile")
stopifnot(is.integer(s),identical(s,sort(s)),identical(dim(ci$am_CI),c(p,10L)),
          identical(dim(cq$dm_CI),c(p,10L)),
          all(ci$am_CI[,seq(1,10,2)] <= ci$am_CI[,seq(2,10,2)]))
# Streaming original-basis variance and mean versus full retained draws.
for (i in seq_len(p)) {
  for (e in c("a","d")) {
    array <- m$fit[[paste0("tracked_",e)]]
    co <- m$fit$genetic_rotation %*% matrix(array[,i,,drop=FALSE],nrow=5)
    stopifnot(isTRUE(all.equal(rowMeans(co),m$fit[[paste0(e,"_coef")]][,i],tolerance=1e-9)),
              isTRUE(all.equal(apply(co,1,sd),m$fit[[paste0(e,"_sd")]][,i],tolerance=1e-9)))
  }
}
# A one-dimensional scalar fit has two interval columns per marker.
b <- MFGWAS(Y,X,Xc,12,model="scalar_all",burnin=4,seed=42)
stopifnot(identical(dim(CI(b,afterburnin=12)$am_CI),c(p,2L)),
          is.null(b$fit$tracked_a), b$fit$dc==1L)
# Check scalar quantile shape (including single marker subset).
bq <- MFGWAS(Y,X,Xc,12,model="scalar_genetic",burnin=4,seed=42,keep_draws=TRUE)
stopifnot(identical(dim(CI(bq,p=1,afterburnin=12,method="quantile")$am_CI),c(1L,2L)))
# Identical ambient seeds provide reproducible chains.
set.seed(43); m1 <- MFGWAS(Y,X,NULL,5,burnin=1)
set.seed(43); m2 <- MFGWAS(Y,X,NULL,5,burnin=1)
stopifnot(identical(m1$fit$trace,m2$fit$trace))
cat("Legacy API, uncertainty and reproducibility tests passed.\n")
