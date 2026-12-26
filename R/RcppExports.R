# Generated Rcpp interface; regenerate with Rcpp::compileAttributes().
gibbs_coeff_cpp <- function(Rres, Xa, Xd, Xc, Qg, Qc, eg, ec, norms, A, D, C, tau_a, tau_d, lambda2_a, lambda2_d, sigma2, J, nuisance_var) {
    .Call(`_FMM_gibbs_coeff_cpp`, Rres, Xa, Xd, Xc, Qg, Qc, eg, ec, norms, A, D, C, tau_a, tau_d, lambda2_a, lambda2_d, sigma2, J, nuisance_var)
}
