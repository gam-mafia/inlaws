#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern SEXP mln_inner(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_block(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_factor(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_gh_accumulate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_gh(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_multinomial(SEXP, SEXP, SEXP, SEXP);
extern SEXP mln_hdelta(SEXP, SEXP, SEXP);
extern SEXP mln_qcv(SEXP, SEXP, SEXP);

extern SEXP mln_deletion(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                         SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
    {"mln_inner",  (DL_FUNC) &mln_inner,  7},
    {"mln_block",  (DL_FUNC) &mln_block,  7},
    {"mln_factor", (DL_FUNC) &mln_factor, 8},
    {"mln_gh_accumulate", (DL_FUNC) &mln_gh_accumulate, 8},
    {"mln_gh",     (DL_FUNC) &mln_gh,     8},
    {"mln_multinomial", (DL_FUNC) &mln_multinomial, 4},
    {"mln_hdelta", (DL_FUNC) &mln_hdelta, 3},
    {"mln_qcv",    (DL_FUNC) &mln_qcv,    3},
    {"mln_deletion", (DL_FUNC) &mln_deletion, 15},
    {NULL, NULL, 0}
};

void attribute_visible R_init_inlaws(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
