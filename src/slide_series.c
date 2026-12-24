/*
 * Slide one test series along a set of reference series and compute, for every
 * position with enough overlap, the Pearson correlation of the ring widths and
 * of both transformed series, and the number of (semi-)synchronous growth
 * changes. Called from slide_series() in R/crossdate_windows.R.
 */
#include <math.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>

enum {
  REF, SHIFT, OVERLAP, R_RAW, N_TBP, R_TBP, N_THO, R_THO, N_SIGN, N_SAME,
  N_SEMI, N_COLUMNS
};

static const char *COLUMN_NAMES[N_COLUMNS] = {
  "ref", "shift", "overlap", "r_raw", "n_tbp", "r_tbp", "n_tho", "r_tho",
  "n_sign", "n_same", "n_semi"
};

static const SEXPTYPE COLUMN_TYPES[N_COLUMNS] = {
  INTSXP, INTSXP, INTSXP, REALSXP, INTSXP, REALSXP, INTSXP, REALSXP, INTSXP,
  INTSXP, INTSXP
};

static double mean_of(const double *v, int n)
{
  long double sum = 0.0;
  for (int k = 0; k < n; k++) sum += v[k];
  long double mean = sum / n;
  /* second pass reduces rounding error, as in stats::cor() */
  sum = 0.0;
  for (int k = 0; k < n; k++) sum += v[k] - mean;
  return (double) (mean + sum / n);
}

/*
 * Pearson correlation over the values present in both series. Follows the
 * arithmetic of stats::cor(), so that both give the same result. Returns NA if
 * one of the series does not vary. u and v are work space for n values.
 */
static double correlate(const double *x, const double *y, int n, double *u,
                        double *v, int *n_common)
{
  int m = 0;
  for (int k = 0; k < n; k++) {
    if (!ISNAN(x[k]) && !ISNAN(y[k])) {
      u[m] = x[k];
      v[m] = y[k];
      m++;
    }
  }
  *n_common = m;
  if (m < 2) return NA_REAL;

  const long double mean_u = mean_of(u, m), mean_v = mean_of(v, m);
  long double suu = 0.0, svv = 0.0, suv = 0.0;
  for (int k = 0; k < m; k++) {
    const long double du = u[k] - mean_u, dv = v[k] - mean_v;
    suu += du * du;
    svv += dv * dv;
    suv += du * dv;
  }
  const double sd_u = (double) sqrtl(suu / (m - 1));
  const double sd_v = (double) sqrtl(svv / (m - 1));
  if (sd_u == 0.0 || sd_v == 0.0) return NA_REAL;

  const double r = (double) (suv / (m - 1)) / (sd_u * sd_v);
  return fmax2(-1.0, fmin2(1.0, r));
}

/* First and last row (from 0) with a measurement; last < first if none. */
static void measured_span(const double *x, int n, int *first, int *last)
{
  *first = 0;
  *last = n - 1;
  while (*first < n && ISNAN(x[*first])) (*first)++;
  while (*last >= *first && ISNAN(x[*last])) (*last)--;
}

/*
 * x_, y_: lists with the elements raw, tbp, tho and sign, in that order; vectors
 * for the test series, matrices with one column per reference for y.
 * shifts_: first and last shift; ring p of x is compared with ring p + shift of y.
 */
SEXP slide_series_c(SEXP x_, SEXP y_, SEXP shifts_, SEXP min_overlap_)
{
  const double *x[4], *y[4];
  for (int s = 0; s < 4; s++) {
    x[s] = REAL(VECTOR_ELT(x_, s));
    y[s] = REAL(VECTOR_ELT(y_, s));
  }
  const int n_x = LENGTH(VECTOR_ELT(x_, 0));
  const int n_y = nrows(VECTOR_ELT(y_, 0));
  const int n_ref = ncols(VECTOR_ELT(y_, 0));
  const int min_overlap = asInteger(min_overlap_);
  const int shift_min = INTEGER(shifts_)[0], shift_max = INTEGER(shifts_)[1];

  int x_first, x_last;
  measured_span(x[0], n_x, &x_first, &x_last);

  /* Shifts to test per reference: those where both spans share min_overlap years */
  int *from = (int *) R_alloc(n_ref, sizeof(int));
  int *to = (int *) R_alloc(n_ref, sizeof(int));
  int *y_first = (int *) R_alloc(n_ref, sizeof(int));
  int *y_last = (int *) R_alloc(n_ref, sizeof(int));
  R_xlen_t max_rows = 0;
  for (int j = 0; j < n_ref; j++) {
    measured_span(y[0] + (R_xlen_t) j * n_y, n_y, &y_first[j], &y_last[j]);
    from[j] = imax2(shift_min, y_first[j] + min_overlap - 1 - x_last);
    to[j] = imin2(shift_max, y_last[j] - min_overlap + 1 - x_first);
    if (x_last - x_first + 1 < min_overlap || y_last[j] - y_first[j] + 1 < min_overlap)
      to[j] = from[j] - 1;
    if (to[j] >= from[j]) max_rows += to[j] - from[j] + 1;
  }

  SEXP out = PROTECT(allocVector(VECSXP, N_COLUMNS));
  SEXP names = PROTECT(allocVector(STRSXP, N_COLUMNS));
  int *icol[N_COLUMNS] = {NULL};
  double *dcol[N_COLUMNS] = {NULL};
  for (int c = 0; c < N_COLUMNS; c++) {
    SEXP column = allocVector(COLUMN_TYPES[c], max_rows);
    SET_VECTOR_ELT(out, c, column);
    SET_STRING_ELT(names, c, mkChar(COLUMN_NAMES[c]));
    if (COLUMN_TYPES[c] == INTSXP) icol[c] = INTEGER(column);
    else dcol[c] = REAL(column);
  }
  setAttrib(out, R_NamesSymbol, names);

  double *u = (double *) R_alloc(n_x, sizeof(double));
  double *v = (double *) R_alloc(n_x, sizeof(double));
  R_xlen_t row = 0;

  for (int j = 0; j < n_ref; j++) {
    R_CheckUserInterrupt();
    const R_xlen_t col = (R_xlen_t) j * n_y;

    for (int shift = from[j]; shift <= to[j]; shift++) {
      const int start = imax2(x_first, y_first[j] - shift);
      const int n = imin2(x_last, y_last[j] - shift) - start + 1;
      const R_xlen_t y_start = col + start + shift;

      int n_common;
      const double r_raw = correlate(x[0] + start, y[0] + y_start, n, u, v, &n_common);
      if (n_common < min_overlap) continue;

      int n_sign = 0, n_same = 0, n_semi = 0;
      const double *sx = x[3] + start, *sy = y[3] + y_start;
      for (int k = 0; k < n; k++) {
        const double difference = fabs(sx[k] - sy[k]); /* NaN if either is NA */
        n_sign += !ISNAN(difference);
        n_same += difference == 0.0;
        n_semi += difference == 1.0;
      }

      icol[REF][row] = j + 1;
      icol[SHIFT][row] = shift;
      icol[OVERLAP][row] = n_common;
      dcol[R_RAW][row] = r_raw;
      icol[N_SIGN][row] = n_sign;
      icol[N_SAME][row] = n_same;
      icol[N_SEMI][row] = n_semi;
      dcol[R_TBP][row] = correlate(x[1] + start, y[1] + y_start, n, u, v, &icol[N_TBP][row]);
      dcol[R_THO][row] = correlate(x[2] + start, y[2] + y_start, n, u, v, &icol[N_THO][row]);
      row++;
    }
  }

  if (row < max_rows) {
    for (int c = 0; c < N_COLUMNS; c++)
      SET_VECTOR_ELT(out, c, xlengthgets(VECTOR_ELT(out, c), row));
  }
  UNPROTECT(2);
  return out;
}

static const R_CallMethodDef CALL_METHODS[] = {
  {"slide_series_c", (DL_FUNC) &slide_series_c, 4},
  {NULL, NULL, 0}
};

void R_init_fellingdater(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, CALL_METHODS, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
