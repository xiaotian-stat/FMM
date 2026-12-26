# Legacy-compatible entry points. The first arguments and their defaults
# match the archived public functions; additional arguments are optional.
MFGWAS <- function(Y, X, Xc, afterburnin = 100,
                   model = c("functional", "scalar_genetic", "scalar_all"),
                   burnin = 498L, v = 5L, basis_mode = c("archived", "nested"),
                   seed = NULL, keep_draws = FALSE, track_markers = integer(0),
                   pve = .90, next_fraction = NULL, smooth = TRUE,
                   progress_every = 0L, ...) {
  model <- match.arg(model)
  basis_mode <- match.arg(basis_mode)
  prep <- prepare_fmm(Y, X, Xc, v = v, pve = pve,
                      next_fraction = next_fraction, smooth = smooth,
                      basis_mode = basis_mode)
  if (!is.logical(keep_draws) || length(keep_draws) != 1L || is.na(keep_draws))
    stop("keep_draws must be TRUE or FALSE.")
  if (keep_draws) track_markers <- seq_len(prep$p)
  fit <- fit_fmm(prep, mode = model, burnin = burnin, draws = afterburnin,
                 seed = seed, track_markers = track_markers,
                 progress_every = progress_every, ...)
  structure(list(fit = fit, prep = prep, afterburnin = fit$draws,
                 am_mean = t(fit$a_coef), dm_mean = t(fit$d_coef),
                 ck_mean = t(fit$c_coef)), class = "MFGWAS")
}

check_legacy_result <- function(iter_res) {
  if (!inherits(iter_res, "MFGWAS"))
    stop("iter_res must come from this package's MFGWAS(); refit historical results.")
  iter_res$fit
}

check_requested_draws <- function(iter_res, afterburnin, supplied) {
  if (supplied && (length(afterburnin) != 1L || !is.finite(afterburnin) ||
                   afterburnin != iter_res$afterburnin))
    warning("Using all ", iter_res$afterburnin,
            " retained posterior iterations from MFGWAS(), not afterburnin.")
  invisible(NULL)
}

selectSNP <- function(iter_res, Y, X, Xc, afterburnin = 1000,
                      criterion = c("marginal", "legacy"),
                      score = c("curve", "basis"), max_markers = 100L,
                      min_markers = 0L, details = FALSE) {
  fit <- check_legacy_result(iter_res)
  check_requested_draws(iter_res, afterburnin, !missing(afterburnin))
  prep <- iter_res$prep
  # Prevent mistakenly passing a different dataset to an archived call.
  y <- as.matrix(Y); g <- encode_genotypes(X)
  xc <- as_covariates(Xc, prep$n)
  same <- function(a,b) identical(dim(a),dim(b)) &&
    isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=0))
  if (!same(y,prep$Y) || !same(g$a,prep$Xa) || !same(g$d,prep$Xd) ||
      !same(xc,prep$Xc))
    stop("Y, X and Xc must match the data originally fitted by MFGWAS().")
  sel <- select_markers(fit, prep, max_markers = max_markers,
                        criterion = match.arg(criterion), score = match.arg(score),
                        min_markers = min_markers)
  if (details) sel else sort(as.integer(sel$selected))
}

CI <- function(iter_res, p = 3000, afterburnin = 1000,
               level = .95, method = c("normal", "quantile")) {
  fit <- check_legacy_result(iter_res)
  check_requested_draws(iter_res, afterburnin, !missing(afterburnin))
  if (missing(p)) p <- ncol(fit$a_coef)
  if (length(p) != 1L || !is.finite(p) || p != as.integer(p) ||
      p < 1L || p > ncol(fit$a_coef)) stop("Invalid p.")
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between 0 and 1.")
  if (fit$draws < 2L) stop("CI requires at least two retained draws.")
  method <- match.arg(method)
  markers <- seq_len(p); d <- fit$dg
  ans_a <- ans_d <- matrix(NA_real_,p,2L*d)
  lo <- seq.int(1L,2L*d,by=2L); hi <- lo+1L
  if (method == "normal") {
    z <- stats::qnorm((1+level)/2)
    am <- t(fit$a_coef[,markers,drop=FALSE]); asd <- t(fit$a_sd[,markers,drop=FALSE])
    dm <- t(fit$d_coef[,markers,drop=FALSE]); dsd <- t(fit$d_sd[,markers,drop=FALSE])
    ans_a[,lo] <- am-z*asd; ans_a[,hi] <- am+z*asd
    ans_d[,lo] <- dm-z*dsd; ans_d[,hi] <- dm+z*dsd
  } else {
    idx <- match(markers,fit$track_markers)
    if (anyNA(idx)) stop("Quantile intervals require keep_draws=TRUE or all requested markers tracked.")
    probs <- c((1-level)/2,(1+level)/2)
    interval <- function(arr,m) {
      draws <- fit$genetic_rotation %*% matrix(arr[,m,,drop=FALSE],nrow=d)
      as.vector(apply(draws,1,stats::quantile,probs=probs,names=FALSE))
    }
    for (m in markers) {
      ans_a[m,] <- interval(fit$tracked_a,idx[m])
      ans_d[m,] <- interval(fit$tracked_d,idx[m])
    }
  }
  # Original p x 2*v layout: alternating lower and upper columns.
  list(am_CI = ans_a, dm_CI = ans_d)
}
