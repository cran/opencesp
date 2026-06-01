#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_data_matrix(SEXP, SEXP, SEXP);
extern SEXP C_pgb_params(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pgb_fit(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pgb_best_iter(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pgb_predict(SEXP, SEXP);
extern SEXP predict_cde_pgb_cpp(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"C_data_matrix", (DL_FUNC) &C_data_matrix, 3},
  {"C_pgb_params", (DL_FUNC) &C_pgb_params, 8},
  {"C_pgb_fit", (DL_FUNC) &C_pgb_fit, 5},
  {"C_pgb_best_iter", (DL_FUNC) &C_pgb_best_iter, 7},
  {"C_pgb_predict", (DL_FUNC) &C_pgb_predict, 2},
  {"predict_cde_pgb_cpp", (DL_FUNC) &predict_cde_pgb_cpp, 4},
  {NULL, NULL, 0}
};

void R_init_opencesp(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
