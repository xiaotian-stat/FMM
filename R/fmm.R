# Efficient Bayesian functional mixed-effects GWAS (balanced repeated curves).

encode_genotypes <- function(X) {
  x <- as.matrix(X)
  if (!length(x) || anyNA(x)) stop("X must be nonempty with no missing genotypes.")
  if (is.numeric(x)) {
    if (!all(x %in% 0:2)) stop("Numeric genotypes must be coded 0, 1, 2.")
    a <- x - 1
    d <- 1.0 * (x == 1)
  } else {
    if (!all(x %in% c("aa", "Aa", "aA", "AA")))
      stop("Expected aa, Aa/aA, AA genotypes (or numeric 0, 1, 2).")
    a <- 1.0 * (x == "AA") - 1.0 * (x == "aa")
    d <- 1.0 * (x == "Aa" | x == "aA")
  }
  storage.mode(a) <- storage.mode(d) <- "double"
  list(a = a, d = d)
}

as_covariates <- function(Xc, n) {
  x <- if (is.null(Xc)) matrix(0, n, 0) else as.matrix(Xc)
  if (nrow(x) != n || !is.numeric(x) || any(!is.finite(x)))
    stop("Xc must be a finite numeric matrix with one row per subject.")
  storage.mode(x) <- "double"
  x
}

# For subject-major rows and a common J, this is algebraically the same as
# cov(all within-subject oriented pair differences)/2 in the old code.
# It avoids creating I * choose(J,2) rows. Center the pair differences exactly.
within_pair_cov <- function(Y, n, J, Ybar = NULL) {
  if (J < 2L) stop("At least two repeated curves per subject are required.")
  subject <- rep(seq_len(n), each = J)
  if (is.null(Ybar)) Ybar <- rowsum(Y, subject, reorder = FALSE) / J
  centered <- Y - Ybar[subject, , drop = FALSE]
  pairs <- n * J * (J - 1) / 2
  if (pairs <= 1) stop("At least two within-subject pairs are required.")
  w <- rep(J + 1 - 2 * seq_len(J), times = n)
  sum_diff <- as.numeric(crossprod(w, Y))
  S <- (J * crossprod(centered) - tcrossprod(sum_diff) / pairs) /
    (2 * (pairs - 1))
  (S + t(S)) / 2
}

# Reproduce the archive's smoothed-eigenvector covariance estimator,
# not an undocumented claim that FACE was used in these scripts.
fpca_archive <- function(Y, n, J, Ybar, grid, pve = .90,
                         next_fraction = 1 / ncol(Y), smooth = TRUE) {
  if (!is.finite(pve) || pve <= 0 || pve >= 1 ||
      !is.finite(next_fraction) || next_fraction < 0 || next_fraction >= 1)
    stop("Invalid FPCA thresholds.")
  G <- within_pair_cov(Y, n, J, Ybar)
  e <- eigen(G, symmetric = TRUE)
  tol <- max(abs(e$values)) * 1e-10
  keep <- which(e$values > max(tol, .Machine$double.eps))
  if (!length(keep)) stop("No positive within-subject covariance eigenvalue.")
  U <- e$vectors[, keep, drop = FALSE]
  D <- e$values[keep]
  if (smooth && length(grid) >= 4L) {
    for (k in seq_along(D)) {
      z <- stats::smooth.spline(grid, U[, k], all.knots = TRUE)$y
      z_norm <- sqrt(sum(z^2))
      if (is.finite(z_norm) && z_norm > 0) U[, k] <- z / z_norm
    }
  }
  Gs <- tcrossprod(sweep(U, 2, sqrt(D), "*"))
  es <- eigen(Gs, symmetric = TRUE)
  values <- pmax(es$values, 0)
  frac <- values / sum(values)
  positive <- sum(values > max(values) * 1e-12)
  L <- min(which(cumsum(frac) >= pve))
  L <- min(L, positive)
  while (L < positive && frac[L + 1L] > next_fraction) L <- L + 1L
  Psi <- es$vectors[, seq_len(L), drop = FALSE]
  # Consistent signs only; the score likelihood is unchanged by sign flips.
  for (l in seq_len(L)) if (sum(Psi[, l]) < 0) Psi[, l] <- -Psi[, l]
  list(Psi = Psi, eigenvalues = values[seq_len(L)], L = L,
       pve = sum(frac[seq_len(L)]), next_pve = if (L < length(frac)) frac[L+1L] else 0,
       all_pve = frac, grid = grid)
}

prepare_fmm <- function(Y, X, Xc = NULL, v = 5L, pve = .90,
                        next_fraction = NULL, smooth = TRUE,
                        basis_mode = c("archived", "nested")) {
  start <- proc.time()[["elapsed"]]
  basis_mode <- match.arg(basis_mode)
  Y <- as.matrix(Y); X <- as.matrix(X)
  if (!is.numeric(Y) || any(!is.finite(Y))) stop("Y must be finite numeric.")
  storage.mode(Y) <- "double"
  n <- nrow(X); K <- ncol(Y); p <- ncol(X)
  if (n < 2 || p < 1 || K < 5 || nrow(Y) %% n != 0)
    stop("Expected balanced data: I*J response rows, I predictor rows, K >= 5.")
  J <- nrow(Y) %/% n
  if (J < 2) stop("J must be at least 2.")
  if (length(v) != 1L || !is.finite(v) || v < 4L || v >= K || v != as.integer(v))
    stop("Choose integer spline df v >= 4 and v < K.")
  Xc <- as_covariates(Xc, n)
  geno <- encode_genotypes(X)
  subject <- rep(seq_len(n), each = J)
  Ybar <- rowsum(Y, subject, reorder = FALSE) / J
  grid <- seq_len(K) / K # archive's fitted grid, same relative spacing as [0,1]
  B <- unclass(splines::bs(grid, df = v, degree = 3, intercept = FALSE))
  # Optional strict nesting: retain all archive columns and add a constant.
  Bg <- if (basis_mode == "nested") cbind(1, B) else B
  if (is.null(next_fraction)) next_fraction <- 1 / K
  fp <- fpca_archive(Y, n, J, Ybar, grid, pve, next_fraction, smooth)
  marker_names <- colnames(X)
  if (is.null(marker_names)) marker_names <- paste0("Marker_", seq_len(p))
  list(Y = Y, Ybar = Ybar, Xa = geno$a, Xd = geno$d, Xc = Xc,
       marker_names = marker_names, n = n, J = J, K = K, p = p, q = ncol(Xc),
       subject = subject, B = B, Bg = Bg, grid = grid, fpca = fp,
       norms = list(a = colSums(geno$a^2), d = colSums(geno$d^2),
                    c = colSums(Xc^2)), basis_mode = basis_mode,
       prep_sec = proc.time()[["elapsed"]] - start)
}

# Orthogonal rotation diagonalizes the Gram matrix without changing ||b||.
# It preserves the isotropic Bayesian group LASSO prior in the chosen basis.
rotate_basis <- function(B) {
  e <- eigen(crossprod(B), symmetric = TRUE)
  if (min(e$values) <= max(e$values) * 1e-12) stop("Rank-deficient basis.")
  list(B = B %*% e$vectors, V = e$vectors, eigenvalues = e$values)
}

fit_fmm <- function(prep, mode = c("functional", "scalar_genetic", "scalar_all"),
                    burnin = 1000L, draws = 1000L, seed = 1L,
                    alpha_sigma = .01, beta_sigma = 1e-6,
                    alpha_lambda = .01, alpha_global = .1, beta_global = .01,
                    nuisance_var = 5, track_markers = integer(0),
                    progress_every = 0L) {
  mode <- match.arg(mode)
  if (burnin < 0 || draws < 1 || burnin != as.integer(burnin) || draws != as.integer(draws))
    stop("burnin/draws must be nonnegative/positive integers.")
  if (any(!is.finite(c(alpha_sigma, beta_sigma, alpha_lambda, alpha_global,
                       beta_global, nuisance_var))) ||
      any(c(alpha_sigma, beta_sigma, alpha_lambda, alpha_global,
            beta_global, nuisance_var) <= 0)) stop("All prior parameters must be positive.")
  if (!is.null(seed)) set.seed(seed)
  start <- proc.time()[["elapsed"]]
  n <- prep$n; J <- prep$J; K <- prep$K; p <- prep$p; q <- prep$q
  Y <- prep$Y; Xa <- prep$Xa; Xd <- prep$Xd; Xc <- prep$Xc
  subject <- prep$subject
  Psi <- prep$fpca$Psi; L <- ncol(Psi)
  one <- matrix(1, K, 1L)
  Bgen <- if (mode == "functional") prep$Bg else one
  Bcov <- if (mode == "scalar_all") one else prep$B
  g <- rotate_basis(Bgen); cv <- rotate_basis(Bcov)
  dg <- ncol(Bgen); dc <- ncol(Bcov)
  joint_qr <- qr(cbind(g$B, cv$B), tol = 1e-10)
  H <- qr.Q(joint_qr)[, seq_len(joint_qr$rank), drop = FALSE]
  Qg <- crossprod(H, g$B); Qc <- crossprod(H, cv$B)
  PsiH <- crossprod(Psi, H)
  YbarH <- prep$Ybar %*% H
  Ypsi <- Y %*% Psi
  Hpsi <- crossprod(H, Psi)
  A <- matrix(0, dg, p); D <- matrix(0, dg, p); C <- matrix(0, dc, q)
  Z <- matrix(0, n * J, L); F <- matrix(0, n, ncol(H))
  tau_a <- tau_d <- rep(1, p)
  lambda2_a <- lambda2_d <- .1
  lambda <- pmax(prep$fpca$eigenvalues, 1e-10)
  beta_lambda <- alpha_lambda * lambda
  sigma2 <- .1
  mA <- A; mD <- D; mC <- C; mZ <- Z
  # Welford moments in the original spline/constant coefficient basis.
  # This allows intervals for every marker without keeping the full chains.
  mAo <- A; mDo <- D; M2A <- A; M2D <- D
  m_lambda <- 0 * lambda; m_sigma <- 0
  trace <- matrix(NA_real_, burnin + draws, 3 + L,
                  dimnames = list(NULL, c("sigma2", "lambda2_a", "lambda2_d",
                                           paste0("pcvar_", seq_len(L)))))
  track_markers <- unique(as.integer(track_markers))
  if (anyNA(track_markers) || any(track_markers < 1 | track_markers > p))
    stop("Invalid track_markers index.")
  tracked_a <- tracked_d <- if (length(track_markers))
    array(NA_real_, c(dg, length(track_markers), draws)) else NULL
  for (it in seq_len(burnin + draws)) {
    # The only marker loop is compiled. No IJ x K matrices are built per marker.
    Zbar <- rowsum(Z, subject, reorder = FALSE) / J
    baseH <- YbarH - Zbar %*% PsiH
    Rres <- baseH - F
    u <- gibbs_coeff_cpp(Rres, Xa, Xd, Xc, Qg, Qc, g$eigenvalues,
                         cv$eigenvalues, prep$norms, A, D, C, tau_a, tau_d,
                         lambda2_a, lambda2_d, sigma2, J, nuisance_var)
    A <- u$A; D <- u$D; C <- u$C
    tau_a <- u$tau_a; tau_d <- u$tau_d
    F <- baseH - u$Rres
    # Re-anchor periodically to limit floating-point drift from rank updates.
    if (it %% 50L == 0L || it == burnin + draws) {
      F <- Xa %*% t(A) %*% t(Qg) + Xd %*% t(D) %*% t(Qg)
      if (q > 0) F <- F + Xc %*% t(C) %*% t(Qc)
    }
    # Global shrinkage hyperparameters: Gamma(shape, rate) in R.
    lambda2_a <- rgamma(1, alpha_global + p * (dg+1)/2,
                       rate = beta_global + dg * sum(tau_a)/2)
    lambda2_d <- rgamma(1, alpha_global + p * (dg+1)/2,
                       rate = beta_global + dg * sum(tau_d)/2)
    # Psi has Euclidean-orthonormal columns. All PC scores update in one draw.
    score_res <- Ypsi - (F %*% Hpsi)[subject, , drop = FALSE]
    zvar <- 1 / (1/sigma2 + 1/lambda)
    Z <- sweep(score_res, 2, zvar/sigma2, "*") +
      sweep(matrix(rnorm(n*J*L), n*J, L), 2, sqrt(zvar), "*")
    lambda <- 1 / rgamma(L, alpha_lambda + n*J/2,
                         rate = beta_lambda + colSums(Z^2)/2)
    # Use the NEW coefficient and score values. Include the normal priors
    # scaled by sigma2, omitted in the archived sigma2 update.
    # Direct residual calculation is stable even for the zero-noise designs.
    E <- Y - (F %*% t(H))[subject, , drop = FALSE] - Z %*% t(Psi)
    rss <- sum(E^2)
    prior_quad <- sum(colSums(A^2)/tau_a) + sum(colSums(D^2)/tau_d) +
      sum(C^2)/nuisance_var
    sigma2 <- 1 / rgamma(1, alpha_sigma + (n*J*K + 2*p*dg + q*dc)/2,
                        rate = beta_sigma + (rss + prior_quad)/2)
    if (!all(is.finite(c(sigma2, lambda, lambda2_a, lambda2_d))) ||
        any(c(sigma2, lambda, lambda2_a, lambda2_d) <= 0))
      stop("Non-finite/nonpositive variance; inspect priors and data.")
    trace[it, ] <- c(sigma2, lambda2_a, lambda2_d, lambda)
    if (it > burnin) {
      k <- it - burnin
      mA <- mA + (A-mA)/k; mD <- mD + (D-mD)/k; mC <- mC + (C-mC)/k
      ao <- g$V %*% A; delta_a <- ao - mAo
      mAo <- mAo + delta_a/k; M2A <- M2A + delta_a*(ao-mAo)
      do <- g$V %*% D; delta_d <- do - mDo
      mDo <- mDo + delta_d/k; M2D <- M2D + delta_d*(do-mDo)
      mZ <- mZ + (Z-mZ)/k
      m_lambda <- m_lambda + (lambda-m_lambda)/k
      m_sigma <- m_sigma + (sigma2-m_sigma)/k
      if (length(track_markers)) {
        tracked_a[, , k] <- A[, track_markers, drop = FALSE]
        tracked_d[, , k] <- D[, track_markers, drop = FALSE]
      }
    }
    if (progress_every > 0 && it %% progress_every == 0)
      message(mode, ": ", it, "/", burnin+draws)
  }
  Acurve <- t(g$B %*% mA); Dcurve <- t(g$B %*% mD)
  Ccurve <- t(cv$B %*% mC)
  rownames(Acurve) <- rownames(Dcurve) <- prep$marker_names
  list(mode = mode, grid = prep$grid, basis_mode = prep$basis_mode,
       A = Acurve, D = Dcurve, C = Ccurve,
       a_coef = mAo, d_coef = mDo, c_coef = cv$V %*% mC,
       a_sd = if (draws > 1L) sqrt(pmax(M2A/(draws-1L),0)) else A*NA_real_,
       d_sd = if (draws > 1L) sqrt(pmax(M2D/(draws-1L),0)) else D*NA_real_,
       genetic_rotation = g$V,
       dg = dg, dc = dc, Psi = Psi, L = L, score_mean = mZ,
       lambda = m_lambda, sigma2 = m_sigma, trace = trace,
       track_markers = track_markers, tracked_a = tracked_a, tracked_d = tracked_d,
       rotated_genetic_basis = g$B, marker_names = prep$marker_names,
       burnin = burnin, draws = draws, seed = seed,
       elapsed_sec = proc.time()[["elapsed"]] - start,
       fpca_pve = prep$fpca$pve, fpca_next_pve = prep$fpca$next_pve)
}

# Subject-level fixed-effect prediction (for truly new subjects). No latent
# score estimation from their responses, so this is safe for held-out RMSE.
predict_fmm <- function(fit, X, Xc = NULL, selected = NULL) {
  x <- as.matrix(X); geno <- encode_genotypes(x)
  if (ncol(x) != nrow(fit$A)) stop("Predictor count differs from training.")
  if (!is.null(colnames(x)) && !identical(colnames(x), fit$marker_names))
    stop("Genotype columns must be in training marker order.")
  cov <- as_covariates(Xc, nrow(x))
  if (ncol(cov) != nrow(fit$C)) stop("Covariate count differs from training.")
  if (is.null(selected)) selected <- seq_len(ncol(x))
  y <- matrix(0, nrow(x), length(fit$grid))
  if (length(selected)) y <- geno$a[, selected, drop = FALSE] %*% fit$A[selected, , drop = FALSE] +
    geno$d[, selected, drop = FALSE] %*% fit$D[selected, , drop = FALSE]
  if (ncol(cov)) y <- y + cov %*% fit$C
  y
}

# Pointwise posterior credible bands for markers requested before fitting.
# Does not store every high-dimensional posterior coefficient draw by default.
credible_bands <- function(fit, marker, prob = .95, effect = c("additive", "dominance")) {
  effect <- match.arg(effect)
  idx <- match(marker, fit$track_markers)
  if (is.na(idx)) stop("Specify this marker in track_markers before fitting.")
  if (!(prob > 0 && prob < 1)) stop("prob must be between 0 and 1.")
  arr <- if (effect == "additive") fit$tracked_a else fit$tracked_d
  B <- fit$rotated_genetic_basis
  coef <- matrix(arr[, idx, , drop = FALSE], nrow = ncol(B))
  fun <- B %*% coef
  cbind(grid = fit$grid, mean = rowMeans(fun),
        lower = apply(fun, 1, quantile, probs = (1-prob)/2),
        upper = apply(fun, 1, quantile, probs = 1-(1-prob)/2))
}

# Screen markers with a common curve-scale score, then select a cutoff by a
# BIC-style plug-in criterion (coefficients/covariance are NOT refit at each k).
# Marginal criterion integrates the random curve effects; optional legacy
# criterion matches archived conditional-residual penalty with corrected IDs.
select_markers <- function(fit, prep, max_markers = 100L,
                           criterion = c("marginal", "legacy"),
                           score = c("curve", "basis"), min_markers = 0L) {
  start <- proc.time()[["elapsed"]]
  criterion <- match.arg(criterion); score <- match.arg(score)
  p <- prep$p; n <- prep$n; J <- prep$J; K <- prep$K
  if (any(!is.finite(c(max_markers,min_markers))) ||
      any(c(max_markers,min_markers) != as.integer(c(max_markers,min_markers))))
    stop("Selection bounds must be finite integers.")
  max_markers <- min(as.integer(max_markers), p)
  if (min_markers < 0 || min_markers > max_markers) stop("Invalid selection bounds.")
  importance <- if (score == "curve") rowMeans(fit$A^2 + fit$D^2) else
    colSums(fit$a_coef^2 + fit$d_coef^2)
  ord <- order(importance, decreasing = TRUE, method = "radix")
  Cfit <- if (prep$q) prep$Xc %*% fit$C else matrix(0, n, K)
  residual <- prep$Ybar - Cfit
  if (criterion == "marginal") {
    # V^-1/2 from the orthonormal residual eigenvectors and variances.
    Psi <- fit$Psi; inv_noise <- 1/sqrt(fit$sigma2)
    W <- diag(inv_noise, K) + sweep(Psi, 2,
      1/sqrt(fit$sigma2 + fit$lambda) - inv_noise, "*") %*% t(Psi)
    R <- residual %*% W; Aw <- fit$A %*% W; Dw <- fit$D %*% W
    # With covariance/nuisance held fixed, omitted terms cancel across k.
    eval_k <- function(k) J * sum(R^2) + 2*fit$dg*k*log(n)
  } else {
    E <- prep$Y - Cfit[prep$subject, , drop = FALSE] - fit$score_mean %*% t(fit$Psi)
    R <- rowsum(E, prep$subject, reorder = FALSE)/J
    within_ss <- sum((E - R[prep$subject, , drop = FALSE])^2)
    N <- n*J*K; Aw <- fit$A; Dw <- fit$D
    eval_k <- function(k) {
      ss <- within_ss + J*sum(R^2) - (J*sum(R))^2/N
      log(max(ss/(N-1), .Machine$double.xmin)) + k*log(n*J)/(n*J)
    }
  }
  bic <- numeric(max_markers+1L)
  bic[1L] <- eval_k(0L)
  if (max_markers > 0) for (k in seq_len(max_markers)) {
    m <- ord[k]  # ranking position -> actual marker ID (fixes archive error)
    R <- R - tcrossprod(prep$Xa[, m], Aw[m, ]) - tcrossprod(prep$Xd[, m], Dw[m, ])
    bic[k+1L] <- eval_k(k)
  }
  if (min_markers > 0) bic[seq_len(min_markers)] <- Inf
  k <- which.min(bic)-1L
  list(selected = ord[seq_len(k)], selected_names = prep$marker_names[ord[seq_len(k)]],
       score = importance, rank = ord, k = k, criterion = criterion,
       score_type = score, criterion_path = data.frame(k = 0:max_markers, value = bic),
       elapsed_sec = proc.time()[["elapsed"]] - start)
}

selection_metrics <- function(selected, scores, true_markers = 1:5) {
  p <- length(scores); true_markers <- unique(as.integer(true_markers))
  if (!length(true_markers) || anyNA(true_markers) || any(true_markers < 1 | true_markers > p) ||
      length(true_markers) == p) stop("Need at least one true and one null marker.")
  tp <- sum(true_markers %in% selected); fp <- sum(!selected %in% true_markers)
  nt <- length(true_markers); nn <- p-nt
  r <- rank(scores, ties.method = "average")
  auc <- (sum(r[true_markers]) - nt*(nt+1)/2)/(nt*nn)
  ans <- c(tpr = tp/nt, fpr = fp/nn, strict_power = as.integer(tp==nt),
           selected = length(selected), tp = tp, fp = fp, auc = auc)
  c(ans, setNames(as.integer(true_markers %in% selected), paste0("power_", true_markers)))
}

# True effect curves from the archived DATA GENERATION scripts, including
# 1-2^t in V--VIII (the archived code differs from Table 1's 1-2t).
archive_truth <- function(scenario, K = 50L) {
  ids <- c("I", "II", "III", "IV", "V", "VI", "VII", "VIII")
  idx <- match(scenario, ids)
  if (is.na(idx)) stop("Unknown archived scenario.")
  A <- D <- matrix(0, 5, K)
  if (idx <= 4) {
    B <- splines::bs(seq(0, 1, length.out = K), df = 5, degree = 3, intercept = FALSE)
    coef_a <- rbind(c(4,1,3,4,2), c(3,3,0,-4,3), c(2,5,0,0,0),
                    c(4,3,0,1,3), c(1,1,1,1,-5))
    A <- coef_a %*% t(B); D[3, ] <- B %*% c(1,1,5,1,1)
    C <- matrix(B %*% c(1,0,-4,-1,4), 1, K)
  } else {
    t <- seq_len(K)/K
    A <- rbind(10*sqrt(t), exp(2*t), 5*t^2, 1-2^t, 10*t)
    D[3, ] <- t^3/3; C <- matrix(t/10, 1, K)
  }
  list(A=A,D=D,C=C)
}

estimation_metrics <- function(fit, selection, truth) {
  k <- nrow(truth$A)
  raw <- mean((fit$A[seq_len(k),,drop=FALSE]-truth$A)^2 +
              (fit$D[seq_len(k),,drop=FALSE]-truth$D)^2)/2
  A <- fit$A[seq_len(k),,drop=FALSE]; D <- fit$D[seq_len(k),,drop=FALSE]
  not_selected <- which(!seq_len(k) %in% selection$selected)
  A[not_selected, ] <- 0; D[not_selected, ] <- 0
  screened <- mean((A-truth$A)^2+(D-truth$D)^2)/2
  c(active_curve_mse=raw, selected_active_curve_mse=screened)
}

# Optional new data generator, using the ARCHIVED design and actual functions.
# Distributionally equivalent, not identical RNG order to the old scripts.
# No files are written and no archived data are modified.
simulate_archive_design <- function(scenario, seed = 1L, J = 10L, K = 50L,
                                    p = 3000L) {
  ids <- c("I","II","III","IV","V","VI","VII","VIII")
  idx <- match(scenario,ids)
  if (is.na(idx) || p < 5 || J < 2 || K < 6) stop("Invalid scenario or dimensions.")
  set.seed(seed)
  n <- if(idx %% 2L == 1L) 100L else 300L
  noise_sd <- if(idx %in% c(3L,4L,7L,8L)) 1 else 0
  maf <- runif(p,.1,.5)
  X <- matrix(rbinom(n*p,2,rep(maf,each=n)),n,p,
              dimnames=list(NULL,paste0("Marker_",seq_len(p))))
  Xc <- matrix(rnorm(n),n,1)
  geno <- encode_genotypes(X)
  truth <- archive_truth(scenario,K)
  fixed <- geno$a[,1:5,drop=FALSE] %*% truth$A +
           geno$d[,1:5,drop=FALSE] %*% truth$D + Xc %*% truth$C
  t <- seq_len(K)/K
  Psi <- cbind(sin(4*pi*t),cos(4*pi*t),sin(8*pi*t),cos(8*pi*t))
  Psi <- sweep(Psi,2,sqrt(colSums(Psi^2)),"/")
  Z <- sweep(matrix(rnorm(n*J*4),n*J,4),2,sqrt(c(1,.9,.6,.5)),"*")
  Y <- fixed[rep(seq_len(n),each=J),,drop=FALSE] + Z %*% t(Psi) +
       matrix(rnorm(n*J*K,sd=noise_sd),n*J,K)
  list(Y=Y,X=X,Xc=Xc,truth=truth,J=J,noise_sd=noise_sd,scenario=scenario,seed=seed)
}
