/* Ball arithmetic with gradients on top of FLINT's arb, for ballc.py.
   An object is a vector of n balls: v[0] is the value, v[1..n-1] the gradient; n = 1: a plain number.
   No function makes a decision from midpoints except x_span (numerical test of order conditions). */
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
typedef struct { slong n; arb_ptr v; } X;
static slong prec = 1000;
void x_prec(long p) { prec = p; }
static X *nw(slong n) { X *x = malloc(sizeof(X)); x->n = n; x->v = _arb_vec_init(n); return x; }
void x_free(X *x) { _arb_vec_clear(x->v, x->n); free(x); }
long x_len(X *x) { return x->n; }
X *x_frac(const char *a, const char *b)
{ X *x = nw(1); fmpq_t q; fmpq_init(q); if (fmpz_set_str(fmpq_numref(q), a, 10) || fmpz_set_str(fmpq_denref(q), b, 10)) abort(); fmpq_canonicalise(q); arb_set_fmpq(x->v, q, prec); fmpq_clear(q); return x; }
/* the interval [a/2^e, b/2^e] */
X *x_dyadic(const char *a, const char *b, long e)
{ X *x = nw(1); fmpz_t s, t; fmpz_init(s); fmpz_init(t); if (fmpz_set_str(s, a, 10) || fmpz_set_str(t, b, 10)) abort(); arf_t f, g; arf_init(f); arf_init(g);
  arf_set_fmpz(f, s); arf_set_fmpz(g, t); arf_mul_2exp_si(f, f, -e); arf_mul_2exp_si(g, g, -e); arb_set_interval_arf(x->v, f, g, prec); arf_clear(f); arf_clear(g); fmpz_clear(s); fmpz_clear(t); return x; }
X *x_comp(X *a, long i) { X *x = nw(1); if (i < a->n) arb_set(x->v, a->v+i); return x; }
X *x_unit(X *a, long i, long n) { X *x = nw(n+1); arb_set(x->v, a->v); arb_one(x->v+i+1); return x; }
X *x_neg(X *a) { X *x = nw(a->n); _arb_vec_neg(x->v, a->v, a->n); return x; }
static X *addsub(X *a, X *b, int s)
{ slong n = FLINT_MAX(a->n, b->n), i; if (a->n != b->n && a->n != 1 && b->n != 1) abort(); X *x = nw(n);
  for (i = 0; i < n; i++) { if (i < a->n) arb_set(x->v+i, a->v+i); if (i < b->n) { if (s) arb_sub(x->v+i, x->v+i, b->v+i, prec); else arb_add(x->v+i, x->v+i, b->v+i, prec); } } return x; }
X *x_add(X *a, X *b) { return addsub(a, b, 0); }
X *x_sub(X *a, X *b) { return addsub(a, b, 1); }
static void addmul(X *x, X *a, X *b, int neg)   /* x += a*b; x has the full length */
{ slong i; if (a->n != b->n && a->n != 1 && b->n != 1) abort();
  if (neg) { for (i = 1; i < b->n; i++) arb_submul(x->v+i, a->v, b->v+i, prec); for (i = 1; i < a->n; i++) arb_submul(x->v+i, b->v, a->v+i, prec); arb_submul(x->v, a->v, b->v, prec); }
  else { for (i = 1; i < b->n; i++) arb_addmul(x->v+i, a->v, b->v+i, prec); for (i = 1; i < a->n; i++) arb_addmul(x->v+i, b->v, a->v+i, prec); arb_addmul(x->v, a->v, b->v, prec); } }
X *x_mul(X *a, X *b) { X *x = nw(FLINT_MAX(a->n, b->n)); addmul(x, a, b, 0); return x; }
X *x_div(X *a, X *b)
{ if (arb_contains_zero(b->v)) return NULL; if (a->n != b->n && a->n != 1 && b->n != 1) abort();
  slong n = FLINT_MAX(a->n, b->n), i; X *x = nw(n); arb_div(x->v, a->v, b->v, prec);
  for (i = 1; i < n; i++) { if (i < a->n) arb_set(x->v+i, a->v+i); if (i < b->n) arb_submul(x->v+i, x->v, b->v+i, prec); arb_div(x->v+i, x->v+i, b->v, prec); } return x; }
X *x_sqrt(X *a) { if (a->n != 1 || !arb_is_positive(a->v)) return NULL; X *x = nw(1); arb_sqrt(x->v, a->v, prec); return x; }
X *x_dot(X **a, X **b, long m) { slong n = 1; long i; for (i = 0; i < m; i++) { n = FLINT_MAX(n, a[i]->n); n = FLINT_MAX(n, b[i]->n); } X *x = nw(n); for (i = 0; i < m; i++) addmul(x, a[i], b[i], 0); return x; }
X *x_mid(X *a) { X *x = nw(1); arb_get_mid_arb(x->v, a->v); return x; }
X *x_rad(X *a) { X *x = nw(1); arb_get_rad_arb(x->v, a->v); return x; }
X *x_abs(X *a) { X *x = nw(1); arb_abs(x->v, a->v); return x; }
X *x_mag(X *a) { X *x = nw(1); arf_t u; arf_init(u); arb_get_abs_ubound_arf(u, a->v, 60); arb_set_arf(x->v, u); arf_clear(u); return x; }
X *x_mig(X *a) { X *x = nw(1); arf_t u; arf_init(u); arb_get_abs_lbound_arf(u, a->v, 60); arb_set_arf(x->v, u); arf_clear(u); return x; }
X *x_blow(X *a, X *r) { X *x = nw(1); arb_get_mid_arb(x->v, a->v); arf_t u; arf_init(u); arb_get_abs_ubound_arf(u, r->v, 60); arb_add_error_arf(x->v, u); arf_clear(u); return x; }
int x_has0(X *a) { return arb_contains_zero(a->v); }
int x_is0(X *a) { slong i; for (i = 0; i < a->n; i++) if (!arb_is_zero(a->v+i)) return 0; return 1; }
int x_lt(X *a, X *b) { return arb_lt(a->v, b->v); }                    /* certainly a < b */
int x_inside(X *a, X *b) { return arb_contains(b->v, a->v); }
char *x_str(X *a, long d, int radius) { return arb_get_str(a->v, d, radius ? 0 : ARB_STR_NO_RADIUS); }
void x_sfree(char *s) { flint_free(s); }
/* solve M X = B, M n x n, B n x m, Gauss-Jordan with the pivot of largest lower bound; returns 0 if a pivot contains 0 */
int x_solve(X **M, X **B, long n, long m, X **out)
{ slong L = 1, i, j, c, k; for (i = 0; i < n*n; i++) L = FLINT_MAX(L, M[i]->n); for (i = 0; i < n*m; i++) L = FLINT_MAX(L, B[i]->n);
  slong w = n+m; X **T = malloc(n*w*sizeof(X *)); int ok = 1; arf_t u, best; arf_init(u); arf_init(best);
#define t(i, j) T[(i)*w+(j)]
  for (i = 0; i < n; i++) for (j = 0; j < w; j++) { X *s = j < n ? M[i*n+j] : B[i*m+j-n]; t(i, j) = nw(L); for (k = 0; k < s->n; k++) arb_set(t(i, j)->v+k, s->v+k); }
  for (c = 0; c < n && ok; c++)
  { slong p = -1; arf_zero(best); for (i = c; i < n; i++) { arb_get_abs_lbound_arf(u, t(i, c)->v, 60); if (arf_cmp(u, best) > 0) { arf_set(best, u); p = i; } }
    if (p < 0) { ok = 0; break; }
    if (p != c) for (j = 0; j < w; j++) { X *s = t(p, j); t(p, j) = t(c, j); t(c, j) = s; }
    for (j = c+1; j < w; j++) { X *q = x_div(t(c, j), t(c, c)); x_free(t(c, j)); t(c, j) = q; }
    for (i = 0; i < n; i++) if (i != c && !x_is0(t(i, c))) for (j = c+1; j < w; j++) if (!x_is0(t(c, j))) addmul(t(i, j), t(i, c), t(c, j), 1); }
  for (i = 0; i < n; i++) for (j = 0; j < w; j++) { if (ok && j >= n) out[i*m+j-n] = t(i, j); else x_free(t(i, j)); }
  arf_clear(u); arf_clear(best); free(T); return ok; }
/* numerical (midpoints only): append to the echelon basis (nb rows of length n in the matrix E, pivots piv) the N vectors V; returns the new number of rows; lo, hi: log2 of the largest rejected and smallest accepted size */
static void midm(arb_t x) { mag_zero(arb_radref(x)); }
static double lg(const arb_t x) { if (arb_is_zero(x)) return -1e9; fmpz_t e; fmpz_init(e); arf_abs_bound_lt_2exp_fmpz(e, arb_midref(x)); double r = fmpz_get_d(e); fmpz_clear(e); return r; }
static long reduce_add(arb_mat_t E, long *piv, long nb, arb_ptr v, long n, double tol, double *lo, double *hi)
{ long i, j; arb_t q; arb_init(q); double m = -1e9; for (j = 0; j < n; j++) m = FLINT_MAX(m, lg(v+j)); if (m < tol) { arb_clear(q); return nb; }
  for (j = 0; j < n; j++) arb_mul_2exp_si(v+j, v+j, -(long) m);
  for (i = 0; i < nb; i++) { arb_set(q, v+piv[i]); for (j = 0; j < n; j++) { arb_submul(v+j, q, arb_mat_entry(E, i, j), prec); midm(v+j); } }
  long p = 0; for (j = 1; j < n; j++) if (arf_cmpabs(arb_midref(v+j), arb_midref(v+p)) > 0) p = j;
  double s = lg(v+p); if (s < tol) { *lo = FLINT_MAX(*lo, s); arb_clear(q); return nb; }
  *hi = FLINT_MIN(*hi, s); arb_set(q, v+p); for (j = 0; j < n; j++) { arb_div(v+j, v+j, q, prec); midm(v+j); }
  for (i = 0; i < nb; i++) { arb_set(q, arb_mat_entry(E, i, p)); for (j = 0; j < n; j++) { arb_submul(arb_mat_entry(E, i, j), q, v+j, prec); midm(arb_mat_entry(E, i, j)); } }
  for (j = 0; j < n; j++) arb_set(arb_mat_entry(E, nb, j), v+j); piv[nb] = p; arb_clear(q); return nb+1; }
/* Forests by spans. A: n x n (row major), rows: nr x n. S_k = span of pairs (stage vector of a forest with k vertices, product of 1/gamma).
   S_0 = (1,1); S_k = {(Au, kappa/k)} + products S_i * S_(k-i) (words = 1: only c * S_(k-1)). Products are sampled with random integer combinations; enough samples span.
   out[k*nr+r]: r u - kappa*target handled in Python: returns for each k the basis (kmax+1 blocks) through callback-free arrays: B[k] has dim[k] rows of n+1 numbers */
int x_span(X **A, long n, long kmax, double tol, int words, long *dim, double *lo, double *hi, X **out)
{ long k, i, j, l, N = n+1, r; arb_mat_t *S = malloc((kmax+1)*sizeof(arb_mat_t)); long *piv = malloc((N+1)*sizeof(long)); flint_rand_t st; flint_rand_init(st);
  arb_ptr v = _arb_vec_init(N), a = _arb_vec_init(N), b = _arb_vec_init(N);
  for (k = 0; k <= kmax; k++) { arb_mat_init(S[k], N, N); lo[k] = -1e9; hi[k] = 1e9; long nb = 0;
    if (k == 0) { for (j = 0; j < N; j++) arb_one(v+j); nb = reduce_add(S[0], piv, 0, v, N, tol, lo, hi); }
    else { for (i = 0; i < dim[k-1]; i++) { for (l = 0; l < n; l++) { arb_zero(v+l); for (j = 0; j < l; j++) arb_addmul(v+l, A[l*n+j]->v, arb_mat_entry(S[k-1], i, j), prec); midm(v+l); } arb_div_si(v+n, arb_mat_entry(S[k-1], i, n), k, prec); midm(v+n); nb = reduce_add(S[k], piv, nb, v, N, tol, lo+k, hi+k); }
      if (k > 1) for (r = 1; r <= (words ? 1 : k/2); r++) { long pairs = dim[r]*dim[k-r], cnt = pairs <= 2*N ? pairs : 2*N; for (i = 0; i < cnt && nb < N; i++)
        { if (pairs <= 2*N) { for (j = 0; j < N; j++) { arb_set(a+j, arb_mat_entry(S[r], i % dim[r], j)); arb_set(b+j, arb_mat_entry(S[k-r], i/dim[r], j)); } }
          else { _arb_vec_zero(a, N); _arb_vec_zero(b, N); for (l = 0; l < dim[r]; l++) { long c = (long) n_randint(st, 19)-9; for (j = 0; j < N; j++) arb_addmul_si(a+j, arb_mat_entry(S[r], l, j), c, prec); } for (l = 0; l < dim[k-r]; l++) { long c = (long) n_randint(st, 19)-9; for (j = 0; j < N; j++) arb_addmul_si(b+j, arb_mat_entry(S[k-r], l, j), c, prec); } }
          for (j = 0; j < N; j++) { arb_mul(v+j, a+j, b+j, prec); midm(v+j); } nb = reduce_add(S[k], piv, nb, v, N, tol, lo+k, hi+k); } } }
    dim[k] = nb; for (i = 0; i < nb; i++) for (j = 0; j < N; j++) { X *x = nw(1); arb_set(x->v, arb_mat_entry(S[k], i, j)); out[k*N*N+i*N+j] = x; } }
  for (k = 0; k <= kmax; k++) arb_mat_clear(S[k]); free(S); free(piv); _arb_vec_clear(v, N); _arb_vec_clear(a, N); _arb_vec_clear(b, N); flint_rand_clear(st); return 0; }
/* exact: a + b T, a and b in Q[k]/(m), T^2 = disc */
typedef struct { fmpq_poly_t a, b; } E;
static fmpq_poly_t mm, dd; static int init = 0;
E *e_new(void) { E *x = malloc(sizeof(E)); fmpq_poly_init(x->a); fmpq_poly_init(x->b); return x; }
void e_free(E *x) { fmpq_poly_clear(x->a); fmpq_poly_clear(x->b); free(x); }
void e_coef(E *x, int part, long i, const char *num, const char *den) { fmpq_t q; fmpq_init(q); if (fmpz_set_str(fmpq_numref(q), num, 10) || fmpz_set_str(fmpq_denref(q), den, 10)) abort(); fmpq_canonicalise(q); fmpq_poly_set_coeff_fmpq(part ? x->b : x->a, i, q); fmpq_clear(q); }
void e_field(E *m, E *d) { if (!init) { fmpq_poly_init(mm); fmpq_poly_init(dd); init = 1; } fmpq_poly_set(mm, m->a); fmpq_poly_set(dd, d->a); }
E *e_add(E *x, E *y) { E *z = e_new(); fmpq_poly_add(z->a, x->a, y->a); fmpq_poly_add(z->b, x->b, y->b); return z; }
E *e_sub(E *x, E *y) { E *z = e_new(); fmpq_poly_sub(z->a, x->a, y->a); fmpq_poly_sub(z->b, x->b, y->b); return z; }
E *e_mul(E *x, E *y) { E *z = e_new(); fmpq_poly_t t; fmpq_poly_init(t); fmpq_poly_mul(t, x->b, y->b); fmpq_poly_rem(t, t, mm); fmpq_poly_mul(t, t, dd); fmpq_poly_mul(z->a, x->a, y->a); fmpq_poly_add(z->a, z->a, t); fmpq_poly_rem(z->a, z->a, mm);
  fmpq_poly_mul(z->b, x->a, y->b); fmpq_poly_mul(t, x->b, y->a); fmpq_poly_add(z->b, z->b, t); fmpq_poly_rem(z->b, z->b, mm); fmpq_poly_clear(t); return z; }
E *e_divsi(E *x, long c) { E *z = e_new(); fmpq_poly_scalar_div_si(z->a, x->a, c); fmpq_poly_scalar_div_si(z->b, x->b, c); return z; }
E *e_inv(E *x) { fmpq_poly_t n, g, s, t; fmpq_poly_init(n); fmpq_poly_init(g); fmpq_poly_init(s); fmpq_poly_init(t); fmpq_poly_mul(n, x->b, x->b); fmpq_poly_rem(n, n, mm); fmpq_poly_mul(n, n, dd); fmpq_poly_mul(t, x->a, x->a); fmpq_poly_sub(n, t, n); fmpq_poly_rem(n, n, mm);
  fmpq_poly_xgcd(g, s, t, n, mm); E *z = NULL; if (fmpq_poly_is_one(g)) { z = e_new(); fmpq_poly_mul(z->a, x->a, s); fmpq_poly_rem(z->a, z->a, mm); fmpq_poly_mul(z->b, x->b, s); fmpq_poly_rem(z->b, z->b, mm); fmpq_poly_neg(z->b, z->b); } fmpq_poly_clear(n); fmpq_poly_clear(g); fmpq_poly_clear(s); fmpq_poly_clear(t); return z; }
int e_is0(E *x) { return fmpq_poly_is_zero(x->a) && fmpq_poly_is_zero(x->b); }
