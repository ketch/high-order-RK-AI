/* Independent test of the whole simple layer of H (last_pair/README.md, "A complete simple layer"):
   for every irreducible factor phi of the multiplicity-one layer of H modulo p, work in F_q = F_p[k]/phi,
   (1) compute disc_c Phi(k0, x) as a polynomial in x (481 evaluations, Newton interpolation),
   (2) require gcd(C(k0,x), disc) to be linear, giving x0,
   (3) require v1, v5, the constant and leading coefficients of Phi to be nonzero and gcd(Phi, Phi') linear,
       giving the repeated scale c0,
   (4) form the physical quintic f_i = v_i c0^(5-i), the reflected normal S_j = B(Jf, t'^j), and the two
       opposite-prefix equations F = DV - EU, B = P^h(D,E) in the double node G (end_checks/README.md),
       and require degrees 7, 12 and gcd 1.
   Own code from the README definitions (same formulas as indep.c, over F_q). Results are [M].
   Usage: indep_fq regular_p.txt H_p.poly [min_degree max_degree] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_poly.h>
#include <flint/ulong_extras.h>

static ulong P; static nmod_t mod;
static const long Kc[7] = {1, -27, 225, -825, 1485, -1287, 429};
typedef struct { int dk, dx; ulong *c; } bipoly;
static bipoly Pin[6];
static fq_nmod_ctx_t F;
#define E fq_nmod_t
static ulong red(long a) { long r = a % (long)P; if (r < 0) r += P; return (ulong)r; }

static void readfile(const char *fn)
{
    FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(2); }
    if (fscanf(f, "%lu", &P) != 1) exit(2);
    nmod_init(&mod, P);
    for (int t = 0; t < 6; t++) {
        if (fscanf(f, "%d %d", &Pin[t].dk, &Pin[t].dx) != 2) exit(2);
        int n = (Pin[t].dk+1)*(Pin[t].dx+1);
        Pin[t].c = malloc(n * sizeof(ulong));
        for (int i = 0; i < n; i++) if (fscanf(f, "%lu", &Pin[t].c[i]) != 1) exit(2);
    }
    fclose(f);
}

/* univariate in x over F_q at k = k0 */
static void spec(fq_nmod_poly_t out, const bipoly *B, const fq_nmod_t k0)
{
    E s, t; fq_nmod_init(s, F); fq_nmod_init(t, F);
    fq_nmod_poly_zero(out, F);
    for (int j = 0; j <= B->dx; j++) {
        fq_nmod_zero(s, F);
        for (int i = B->dk; i >= 0; i--) { fq_nmod_mul(s, s, k0, F); fq_nmod_set_ui(t, B->c[i*(B->dx+1)+j], F); fq_nmod_add(s, s, t, F); }
        fq_nmod_poly_set_coeff(out, j, s, F);
    }
    fq_nmod_clear(s, F); fq_nmod_clear(t, F);
}

static void det(fq_nmod_t d, fq_nmod_struct *M, int n)
{
    E f, iv, t; fq_nmod_init(f, F); fq_nmod_init(iv, F); fq_nmod_init(t, F);
    fq_nmod_one(d, F);
    for (int c = 0; c < n; c++) {
        int piv = -1;
        for (int r = c; r < n; r++) if (!fq_nmod_is_zero(M + r*n+c, F)) { piv = r; break; }
        if (piv < 0) { fq_nmod_zero(d, F); goto done; }
        if (piv != c) { for (int j = 0; j < n; j++) fq_nmod_swap(M + c*n+j, M + piv*n+j, F); fq_nmod_neg(d, d, F); }
        fq_nmod_mul(d, d, M + c*n+c, F);
        fq_nmod_inv(iv, M + c*n+c, F);
        for (int r = c+1; r < n; r++) if (!fq_nmod_is_zero(M + r*n+c, F)) {
            fq_nmod_mul(f, M + r*n+c, iv, F);
            for (int j = c; j < n; j++) { fq_nmod_mul(t, f, M + c*n+j, F); fq_nmod_sub(M + r*n+j, M + r*n+j, t, F); }
        }
    }
done:
    fq_nmod_clear(f, F); fq_nmod_clear(iv, F); fq_nmod_clear(t, F);
}

static fq_nmod_struct *mat(int n) { fq_nmod_struct *M = flint_malloc(n*sizeof(fq_nmod_struct)); for (int i = 0; i < n; i++) fq_nmod_init(M+i, F); return M; }
static void matfree(fq_nmod_struct *M, int n) { for (int i = 0; i < n; i++) fq_nmod_clear(M+i, F); flint_free(M); }

/* signed normal m[0..6] of Q_2(v), v[1..5] */
static void normal(fq_nmod_struct *v, fq_nmod_struct *m)
{
    fq_nmod_struct *Q = mat(42), *M = mat(36);
    for (int i = 1; i <= 5; i++) {
        ulong a = n_invmod((i+1) % P, P), b = n_invmod((i+2) % P, P);
        fq_nmod_set(Q + (i-1)*6+0, v+i, F);
        fq_nmod_set(Q + i*6+1, v+i, F);
        fq_nmod_set(Q + (i+1)*6+2, v+i, F);
        fq_nmod_mul_ui(Q + i*6+3, v+i, a, F);
        fq_nmod_mul_ui(Q + (i+1)*6+4, v+i, a, F);
        fq_nmod_mul_ui(Q + (i+1)*6+5, v+i, nmod_mul(a, b, mod), F);
    }
    for (int r = 0; r < 7; r++) {
        int k = 0;
        for (int rr = 0; rr < 7; rr++) if (rr != r) for (int j = 0; j < 6; j++) fq_nmod_set(M + k++, Q + rr*6+j, F);
        det(m + r, M, 6);
        if (r % 2) fq_nmod_neg(m + r, m + r, F);
    }
    matfree(Q, 42); matfree(M, 36);
}

/* formal discriminant of a_0 + ... + a_6 c^6 up to a fixed nonzero constant */
static void disc6(fq_nmod_t out, fq_nmod_struct *a)
{
    fq_nmod_struct *S = mat(121), *d = mat(6);
    for (int i = 0; i < 6; i++) fq_nmod_mul_ui(d+i, a+i+1, i+1, F);
    for (int r = 0; r < 5; r++) for (int j = 0; j <= 6; j++) fq_nmod_set(S + r*11 + r + j, a + 6 - j, F);
    for (int r = 0; r < 6; r++) for (int j = 0; j <= 5; j++) fq_nmod_set(S + (5+r)*11 + r + j, d + 5 - j, F);
    fq_nmod_one(S + 0, F); fq_nmod_set_ui(S + 5*11, 6, F);
    det(out, S, 11);
    matfree(S, 121); matfree(d, 6);
}

/* Newton interpolation at rational points xs[0..n-1] */
static void interp(fq_nmod_poly_t g, const ulong *xs, fq_nmod_struct *ys, int n)
{
    fq_nmod_struct *c = mat(n);
    for (int i = 0; i < n; i++) fq_nmod_set(c+i, ys+i, F);
    for (int j = 1; j < n; j++)
        for (int i = n-1; i >= j; i--) {
            fq_nmod_sub(c+i, c+i, c+i-1, F);
            fq_nmod_mul_ui(c+i, c+i, n_invmod(nmod_sub(xs[i], xs[i-j], mod), P), F);
        }
    /* Horner: g = c_{n-1}; g = g (x - x_i) + c_i */
    fq_nmod_poly_t lin; fq_nmod_poly_init(lin, F);
    E t; fq_nmod_init(t, F);
    fq_nmod_poly_zero(g, F); fq_nmod_poly_set_coeff(g, 0, c+n-1, F);
    for (int i = n-2; i >= 0; i--) {
        fq_nmod_poly_zero(lin, F); fq_nmod_one(t, F); fq_nmod_poly_set_coeff(lin, 1, t, F);
        fq_nmod_set_ui(t, nmod_neg(xs[i], mod), F); fq_nmod_poly_set_coeff(lin, 0, t, F);
        fq_nmod_poly_mul(g, g, lin, F);
        fq_nmod_poly_get_coeff(t, g, 0, F); fq_nmod_add(t, t, c+i, F); fq_nmod_poly_set_coeff(g, 0, t, F);
    }
    fq_nmod_poly_clear(lin, F); fq_nmod_clear(t, F); matfree(c, n);
}

static ulong fact(int n) { ulong r = 1; for (int i = 2; i <= n; i++) r = nmod_mul(r, i, mod); return r; }

static void prefix_test(fq_nmod_struct *S, long *dF, long *dB, long *dg)
{
    fq_nmod_poly_t Hj[7], Pc[4], a1, a2, a3, D, Ee, U, V, Fp, Bp, pw;
    E t; fq_nmod_init(t, F);
    for (int j = 1; j <= 6; j++) { fq_nmod_poly_init(Hj[j], F); fq_nmod_poly_set_coeff(Hj[j], 0, S+j+1, F); fq_nmod_neg(t, S+j, F); fq_nmod_poly_set_coeff(Hj[j], 1, t, F); }
    fq_nmod_poly_init(a1, F); fq_nmod_poly_init(a2, F); fq_nmod_poly_init(a3, F);
    int perm[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; int sgn[6] = {1,-1,-1,1,1,-1};
    for (int jj = 0; jj < 4; jj++) {
        int cols[3], q = 0; for (int s = 0; s < 4; s++) if (s != jj) cols[q++] = s;
        fq_nmod_poly_init(Pc[jj], F);
        for (int q2 = 0; q2 < 6; q2++) {
            fq_nmod_poly_mul(a1, Hj[1 + cols[perm[q2][0]]], Hj[2 + cols[perm[q2][1]]], F);
            fq_nmod_poly_mul(a2, a1, Hj[3 + cols[perm[q2][2]]], F);
            if (sgn[q2] * ((jj % 2) ? -1 : 1) > 0) fq_nmod_poly_add(Pc[jj], Pc[jj], a2, F); else fq_nmod_poly_sub(Pc[jj], Pc[jj], a2, F);
        }
    }
    fq_nmod_poly_init(D, F); fq_nmod_poly_init(Ee, F); fq_nmod_poly_init(U, F); fq_nmod_poly_init(V, F);
    fq_nmod_poly_init(Fp, F); fq_nmod_poly_init(Bp, F); fq_nmod_poly_init(pw, F);
    for (int j = 0; j < 4; j++) {
        fq_nmod_mul_ui(t, S+j+4, nmod_mul(2, n_invmod((j+3)*(j+4), P), mod), F); fq_nmod_poly_scalar_mul_fq_nmod(a1, Pc[j], t, F); fq_nmod_poly_add(D, D, a1, F);
        fq_nmod_mul_ui(t, S+j+3, n_invmod((j+2)*(j+3), P), F); fq_nmod_poly_scalar_mul_fq_nmod(a1, Pc[j], t, F); fq_nmod_poly_add(Ee, Ee, a1, F);
        fq_nmod_poly_mul(a2, Pc[j], Hj[j+3], F); fq_nmod_set_ui(t, nmod_mul(2, n_invmod(j+3, P), mod), F); fq_nmod_poly_scalar_mul_fq_nmod(a2, a2, t, F); fq_nmod_poly_add(U, U, a2, F);
        fq_nmod_poly_mul(a2, Pc[j], Hj[j+2], F); fq_nmod_set_ui(t, n_invmod(j+2, P), F); fq_nmod_poly_scalar_mul_fq_nmod(a2, a2, t, F); fq_nmod_poly_add(V, V, a2, F);
    }
    fq_nmod_poly_mul(a1, D, V, F); fq_nmod_poly_mul(a2, Ee, U, F); fq_nmod_poly_sub(Fp, a1, a2, F);
    for (int j = 0; j < 4; j++) {
        fq_nmod_poly_one(pw, F);
        for (int q = 0; q < j; q++) fq_nmod_poly_mul(pw, pw, D, F);
        for (int q = 0; q < 3 - j; q++) fq_nmod_poly_mul(pw, pw, Ee, F);
        fq_nmod_poly_mul(a3, pw, Pc[j], F); fq_nmod_poly_add(Bp, Bp, a3, F);
    }
    fq_nmod_poly_gcd(a1, Fp, Bp, F);
    *dF = fq_nmod_poly_degree(Fp, F); *dB = fq_nmod_poly_degree(Bp, F); *dg = fq_nmod_poly_degree(a1, F);
}

static int test_factor(const nmod_poly_t phi)
{
    fq_nmod_ctx_init_modulus(F, phi, "k");
    E k0, x0, c0, t, u; fq_nmod_init(k0, F); fq_nmod_init(x0, F); fq_nmod_init(c0, F); fq_nmod_init(t, F); fq_nmod_init(u, F);
    fq_nmod_gen(k0, F);
    fq_nmod_poly_t Ck, vk[6], g, gc, Phi, dPhi; fq_nmod_poly_init(Ck, F); fq_nmod_poly_init(g, F); fq_nmod_poly_init(gc, F);
    fq_nmod_poly_init(Phi, F); fq_nmod_poly_init(dPhi, F);
    for (int i = 1; i <= 5; i++) { fq_nmod_poly_init(vk[i], F); spec(vk[i], &Pin[i], k0); }
    spec(Ck, &Pin[0], k0);
    int ok = 1;
    if (fq_nmod_poly_degree(Ck, F) != 29) { printf("  C degree drop\n"); ok = 0; }
    /* disc as a polynomial in x */
    const int NX = 481; ulong xs[481]; fq_nmod_struct *ds = mat(NX), *v = mat(6), *m = mat(7), *a = mat(7);
    for (int j = 0; j < NX; j++) {
        xs[j] = j + 1; fq_nmod_set_ui(t, xs[j], F);
        for (int i = 1; i <= 5; i++) fq_nmod_poly_evaluate_fq_nmod(v+i, vk[i], t, F);
        normal(v, m);
        for (int r = 0; r < 7; r++) fq_nmod_mul_ui(a+r, m+r, red(Kc[r]), F);
        disc6(ds+j, a);
    }
    interp(g, xs, ds, NX);
    fq_nmod_poly_gcd(gc, Ck, g, F);
    if (fq_nmod_poly_degree(gc, F) != 1) { printf("  gcd(C, disc) has degree %ld\n", fq_nmod_poly_degree(gc, F)); ok = 0; goto out; }
    fq_nmod_poly_get_coeff(x0, gc, 0, F); fq_nmod_neg(x0, x0, F);
    for (int i = 1; i <= 5; i++) fq_nmod_poly_evaluate_fq_nmod(v+i, vk[i], x0, F);
    normal(v, m);
    fq_nmod_poly_zero(Phi, F);
    for (int r = 0; r < 7; r++) { fq_nmod_mul_ui(t, m+r, red(Kc[r]), F); fq_nmod_poly_set_coeff(Phi, r, t, F); }
    fq_nmod_poly_derivative(dPhi, Phi, F);
    fq_nmod_poly_gcd(gc, Phi, dPhi, F);
    fq_nmod_poly_get_coeff(t, Phi, 0, F);
    if (fq_nmod_is_zero(v+1, F) || fq_nmod_is_zero(v+5, F) || fq_nmod_poly_degree(Phi, F) != 6 || fq_nmod_is_zero(t, F) || fq_nmod_poly_degree(gc, F) != 1) {
        printf("  outer/extreme/repeated-scale test failed (gcd degree %ld)\n", fq_nmod_poly_degree(gc, F)); ok = 0; goto out;
    }
    fq_nmod_poly_get_coeff(c0, gc, 0, F); fq_nmod_neg(c0, c0, F);
    {
        fq_nmod_struct *fi = mat(6), *S = mat(8);
        for (int i = 1; i <= 5; i++) { fq_nmod_pow_ui(t, c0, 5 - i, F); fq_nmod_mul(fi+i, v+i, t, F); }
        for (int j = 1; j <= 7; j++) {
            fq_nmod_zero(S+j, F);
            for (int i = 1; i <= 5; i++) {
                ulong w = nmod_mul(nmod_mul(fact(i), fact(j), mod), n_invmod(fact(i+j+2), P), mod);
                fq_nmod_mul_ui(u, fi+i, w, F); fq_nmod_add(S+j, S+j, u, F);
            }
        }
        long dF, dB, dg; prefix_test(S, &dF, &dB, &dg);
        if (!(dF == 7 && dB == 12 && dg == 0)) { printf("  prefix degrees %ld %ld gcd degree %ld\n", dF, dB, dg); ok = 0; }
        matfree(fi, 6); matfree(S, 8);
    }
out:
    matfree(ds, NX); matfree(v, 6); matfree(m, 7); matfree(a, 7);
    fq_nmod_ctx_clear(F);
    return ok;
}

/* planted control for the F_q port of the prefix test (same construction as mode T of indep.c),
   over F_q = F_p[k]/(k^2 - r) with random elements of F_q */
static void planted(ulong seed)
{
    nmod_poly_t mo; nmod_poly_init(mo, P); flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, seed, seed+1);
    do { nmod_poly_zero(mo); nmod_poly_set_coeff_ui(mo, 2, 1); nmod_poly_set_coeff_ui(mo, 0, n_randint(st, P)); } while (!nmod_poly_is_irreducible(mo));
    fq_nmod_ctx_init_modulus(F, mo, "k");
    for (int trial = 0; trial < 3; trial++) {
        E c, Y, X, G, y, al, t, u, e, sv; fq_nmod_init(c, F); fq_nmod_init(Y, F); fq_nmod_init(X, F); fq_nmod_init(G, F);
        fq_nmod_init(y, F); fq_nmod_init(al, F); fq_nmod_init(t, F); fq_nmod_init(u, F); fq_nmod_init(e, F); fq_nmod_init(sv, F);
        fq_nmod_rand_not_zero(c, st, F); fq_nmod_rand_not_zero(Y, st, F); fq_nmod_rand_not_zero(X, st, F); fq_nmod_rand_not_zero(G, st, F);
        fq_nmod_inv(t, c, F); fq_nmod_mul(y, Y, t, F);
        fq_nmod_sqr(t, y, F); fq_nmod_mul_ui(u, t, 6, F); fq_nmod_mul_ui(t, y, 15, F); fq_nmod_sub(u, u, t, F); fq_nmod_set_ui(t, 10, F); fq_nmod_add(u, u, t, F);
        fq_nmod_pow_ui(t, y, 3, F); fq_nmod_mul(al, t, u, F);
        fq_nmod_poly_t hp, l; fq_nmod_poly_init(hp, F); fq_nmod_poly_init(l, F);
        fq_nmod_one(t, F); fq_nmod_poly_set_coeff(hp, 1, t, F);
        fq_nmod_struct *roots = mat(4); fq_nmod_mul_ui(roots, c, n_invmod(2, P), F); fq_nmod_set(roots+1, c, F); fq_nmod_set(roots+2, Y, F); fq_nmod_set(roots+3, X, F);
        for (int r = 0; r < 4; r++) { fq_nmod_poly_zero(l, F); fq_nmod_one(t, F); fq_nmod_poly_set_coeff(l, 1, t, F); fq_nmod_neg(t, roots+r, F); fq_nmod_poly_set_coeff(l, 0, t, F); fq_nmod_poly_mul(hp, hp, l, F); }
        fq_nmod_struct *h = mat(8), *N0 = mat(8), *N1 = mat(8), *N = mat(8), *S0 = mat(8), *S1 = mat(8), *S = mat(8);
        for (int i = 1; i <= 5; i++) fq_nmod_poly_get_coeff(h+i, hp, i, F);
        fq_nmod_one(N1+1, F);
        for (int j = 1; j <= 5; j++) {
            fq_nmod_pow_ui(t, Y, j, F); fq_nmod_pow_ui(u, c, j, F); fq_nmod_mul(u, u, al, F); fq_nmod_sub(t, t, u, F);
            fq_nmod_mul(u, X, N0+j, F); fq_nmod_add(N0+j+1, u, t, F); fq_nmod_mul(N1+j+1, X, N1+j, F);
        }
        E A0, A1; fq_nmod_init(A0, F); fq_nmod_init(A1, F);
        for (int i = 1; i <= 5; i++) { fq_nmod_mul(t, h+i, N0+i+1, F); fq_nmod_mul_ui(t, t, n_invmod(i+1, P), F); fq_nmod_add(A0, A0, t, F);
                                       fq_nmod_mul(t, h+i, N1+i+1, F); fq_nmod_mul_ui(t, t, n_invmod(i+1, P), F); fq_nmod_add(A1, A1, t, F); }
        fq_nmod_inv(t, A1, F); fq_nmod_mul(e, A0, t, F); fq_nmod_neg(e, e, F);
        for (int j = 1; j <= 6; j++) { fq_nmod_mul(t, e, N1+j, F); fq_nmod_add(N+j, N0+j, t, F); }
        fq_nmod_one(S1+1, F);
        for (int j = 1; j <= 6; j++) { fq_nmod_mul(t, G, S0+j, F); fq_nmod_add(S0+j+1, t, N+j, F); fq_nmod_mul(S1+j+1, G, S1+j, F); }
        fq_nmod_zero(A0, F); fq_nmod_zero(A1, F);
        for (int i = 1; i <= 5; i++) { ulong w = n_invmod((i+1)*(i+2), P);
            fq_nmod_mul(t, h+i, S0+i+2, F); fq_nmod_mul_ui(t, t, w, F); fq_nmod_add(A0, A0, t, F);
            fq_nmod_mul(t, h+i, S1+i+2, F); fq_nmod_mul_ui(t, t, w, F); fq_nmod_add(A1, A1, t, F); }
        fq_nmod_inv(t, A1, F); fq_nmod_mul(sv, A0, t, F); fq_nmod_neg(sv, sv, F);
        for (int j = 1; j <= 7; j++) { fq_nmod_mul(t, sv, S1+j, F); fq_nmod_add(S+j, S0+j, t, F); }
        long dF, dB, dg; prefix_test(S, &dF, &dB, &dg);
        printf("[M] F_q planted control %d: degrees %ld %ld, gcd degree %ld (expected 7 12 >=1)\n", trial, dF, dB, dg);
        fq_nmod_one(t, F); fq_nmod_add(S+7, S+7, t, F);
        prefix_test(S, &dF, &dB, &dg);
        printf("[M] F_q perturbed S_7: degrees %ld %ld, gcd degree %ld (expected 0)\n", dF, dB, dg);
    }
}

int main(int argc, char **argv)
{
    if (!strcmp(argv[1], "T")) { P = strtoul(argv[2], 0, 10); nmod_init(&mod, P); planted(5); return 0; }
    readfile(argv[1]);
    long dmin = argc > 3 ? atol(argv[3]) : 1, dmax = argc > 4 ? atol(argv[4]) : 100000;
    nmod_poly_t H, sq; nmod_poly_init(H, P); nmod_poly_init(sq, P);
    FILE *f = fopen(argv[2], "r"); if (!nmod_poly_fread(f, H)) { printf("read error\n"); return 2; } fclose(f);
    nmod_poly_factor_t fac; nmod_poly_factor_init(fac); nmod_poly_factor_squarefree(fac, H);
    int found = 0;
    long layer = argc > 5 ? atol(argv[5]) : 1;
    for (long i = 0; i < fac->num; i++) if (fac->exp[i] == layer) { nmod_poly_set(sq, fac->p + i); found = 1; }
    if (!found) { printf("no simple layer\n"); return 1; }
    nmod_poly_factor_t irr; nmod_poly_factor_init(irr); nmod_poly_factor(irr, sq);
    long tested = 0, passed = 0;
    for (long i = 0; i < irr->num; i++) {
        long d = nmod_poly_degree(irr->p + i);
        if (d < dmin || d > dmax) continue;
        int ok = test_factor(irr->p + i);
        printf("[M] p=%lu simple-layer factor of degree %ld: %s\n", P, d, ok ? "passes all steps; opposite-prefix gcd 1" : "FAILED");
        fflush(stdout);
        tested += d; if (ok) passed += d;
    }
    printf("[M] p=%lu: geometric degree tested %ld, passed %ld (simple layer degree %ld)\n", P, tested, passed, nmod_poly_degree(sq));
    return 0;
}
