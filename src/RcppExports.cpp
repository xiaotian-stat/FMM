// Generated Rcpp interface; regenerate with Rcpp::compileAttributes().
#include <Rcpp.h>
using namespace Rcpp;

List gibbs_coeff_cpp(NumericMatrix Rres, NumericMatrix Xa, NumericMatrix Xd, NumericMatrix Xc, NumericMatrix Qg, NumericMatrix Qc, NumericVector eg, NumericVector ec, List norms, NumericMatrix A, NumericMatrix D, NumericMatrix C, NumericVector tau_a, NumericVector tau_d, double lambda2_a, double lambda2_d, double sigma2, int J, double nuisance_var);
RcppExport SEXP _FMM_gibbs_coeff_cpp(SEXP RresSEXP, SEXP XaSEXP, SEXP XdSEXP, SEXP XcSEXP, SEXP QgSEXP, SEXP QcSEXP, SEXP egSEXP, SEXP ecSEXP, SEXP normsSEXP, SEXP ASEXP, SEXP DSEXP, SEXP CSEXP, SEXP tau_aSEXP, SEXP tau_dSEXP, SEXP lambda2_aSEXP, SEXP lambda2_dSEXP, SEXP sigma2SEXP, SEXP JSEXP, SEXP nuisance_varSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< NumericMatrix >::type Rres(RresSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type Xa(XaSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type Xd(XdSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type Xc(XcSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type Qg(QgSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type Qc(QcSEXP);
    Rcpp::traits::input_parameter< NumericVector >::type eg(egSEXP);
    Rcpp::traits::input_parameter< NumericVector >::type ec(ecSEXP);
    Rcpp::traits::input_parameter< List >::type norms(normsSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type A(ASEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type D(DSEXP);
    Rcpp::traits::input_parameter< NumericMatrix >::type C(CSEXP);
    Rcpp::traits::input_parameter< NumericVector >::type tau_a(tau_aSEXP);
    Rcpp::traits::input_parameter< NumericVector >::type tau_d(tau_dSEXP);
    Rcpp::traits::input_parameter< double >::type lambda2_a(lambda2_aSEXP);
    Rcpp::traits::input_parameter< double >::type lambda2_d(lambda2_dSEXP);
    Rcpp::traits::input_parameter< double >::type sigma2(sigma2SEXP);
    Rcpp::traits::input_parameter< int >::type J(JSEXP);
    Rcpp::traits::input_parameter< double >::type nuisance_var(nuisance_varSEXP);
    rcpp_result_gen = Rcpp::wrap(gibbs_coeff_cpp(Rres, Xa, Xd, Xc, Qg, Qc, eg, ec, norms, A, D, C, tau_a, tau_d, lambda2_a, lambda2_d, sigma2, J, nuisance_var));
    return rcpp_result_gen;
END_RCPP
}

static const R_CallMethodDef CallEntries[] = {
    {"_FMM_gibbs_coeff_cpp", (DL_FUNC) &_FMM_gibbs_coeff_cpp, 19},
    {NULL, NULL, 0}
};

RcppExport void R_init_FMM(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
