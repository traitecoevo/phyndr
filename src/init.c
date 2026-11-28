#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP r_descendants(SEXP node, SEXP edge, SEXP ntip);

static const R_CallMethodDef call_methods[] = {
  {"r_descendants", (DL_FUNC) &r_descendants, 3},
  {NULL, NULL, 0}
};

void R_init_phyndr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
