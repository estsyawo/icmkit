// src/init.c
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>           // for NULL
#include <R_ext/Rdynload.h>

/* ---- Forward declarations ---- */
/* .C calls */
extern void Kern_DL (void *, void *, void *, void *);
extern void Kern_Esc(void *, void *, void *, void *);

/* .Call calls */
extern SEXP C_diffZ(SEXP);

/* ---- Registration tables ---- */
static const R_CMethodDef CEntries[] = {
  {"Kern_DL",  (DL_FUNC) &Kern_DL,  4},
  {"Kern_Esc", (DL_FUNC) &Kern_Esc, 4},
  {NULL, NULL, 0}
};

static const R_CallMethodDef CallEntries[] = {
  {"C_diffZ", (DL_FUNC) &C_diffZ, 1},
  {NULL, NULL, 0}
};

/* ---- Init ---- */
void R_init_icmkit(DllInfo *dll)
{
  R_registerRoutines(dll, CEntries, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, FALSE);
}
