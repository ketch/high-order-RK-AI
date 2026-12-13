/* Independent modular checks of the branch-2 divisor count (cgpt/order14-24/interior/last_pair/README.md).
   Written from the definitions in the README, not from the code in cgpt/.

   Q_2(v) = [v, t v, t^2 v, J v, t J v, J^2 v], coefficient rows t^1..t^7, v = sum_{i=1}^5 v_i t^i.
   m_{r-1} = (-1)^(r-1) det(Q_2 without row r), r = 1..7  (signed normal).
   Phi(c) = sum_{j=1}^7 K_j m_{j-1} c^(j-1), K = (1,-27,225,-825,1485,-1287,429).
   disc = formal discriminant of the sextic Phi (division-free: Sylvester matrix of Phi, Phi' with the
   factor a_6 removed from its first column).

   Modes:
     H file           H(k) = Res_x(C(k,x), disc_c Phi(k,x,c)) at formal x-degrees 29 and 480, with the
                      chart content k^2 removed from the cofactors; print degree and squarefree layers.
     D file seed      moving degrees d_I of the maps (v_i)_{i in I} on C(k,x)=0, all 26 subsets |I|>=2,
                      from Res_x(C, sum_{i in I} r_i v_i) for two random weight vectors.
     E p seed         weight orders of the reduced discriminant D_* = D/(v1^10 v5^5) on coordinate sets I,
                      at a random point (orders in s after v_i -> s v_i for i in I).
   All arithmetic is modulo the prime in the input file (or argument). Results are [M]. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

static nmod_t mod;
static ulong P;
static const long Kc[7] = {1, -27, 225, -825, 1485, -1287, 429};

static ulong red(long a) { long r = a % (long)P; if (r < 0) r += P; return (ulong)r; }
static ulong mul(ulong a, ulong b) { return nmod_mul(a, b, mod); }
static ulong add(ulong a, ulong b) { return nmod_add(a, b, mod); }
static ulong sub(ulong a, ulong b) { return nmod_sub(a, b, mod); }
static ulong inv(ulong a) { return n_invmod(a, P); }

/* determinant of n x n matrix (row-major, destroyed) */
static ulong det(ulong *M, int n)
{
    ulong d = 1;
    for (int c = 0; c < n; c++) {
        int piv = -1;
        for (int r = c; r < n; r++) if (M[r*n+c]) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != c) { for (int j = 0; j < n; j++) { ulong t = M[c*n+j]; M[c*n+j] = M[piv*n+j]; M[piv*n+j] = t; } d = nmod_neg(d, mod); }
        d = mul(d, M[c*n+c]);
        ulong iv = inv(M[c*n+c]);
        for (int r = c+1; r < n; r++) if (M[r*n+c]) {
            ulong f = mul(M[r*n+c], iv);
            for (int j = c; j < n; j++) M[r*n+j] = sub(M[r*n+j], mul(f, M[c*n+j]));
        }
    }
    return d;
}

static ulong invs[16];

/* signed normal m[0..6] of Q_2(v), v[1..5] */
static void normal(const ulong *v, ulong *m)
{
    ulong Q[7][6]; memset(Q, 0, sizeof Q);
    for (int i = 1; i <= 5; i++) {
        ulong vi = v[i];
        Q[i-1][0] = vi;                                   /* v      : t^i     */
        Q[i][1] = vi;                                     /* t v    : t^(i+1) */
        if (i+1 <= 6) Q[i+1][2] = vi;                     /* t^2 v  : t^(i+2) */
        Q[i][3] = mul(vi, invs[i+1]);                     /* J v    : t^(i+1) */
        if (i+1 <= 6) Q[i+1][4] = mul(vi, invs[i+1]);     /* t J v  : t^(i+2) */
        if (i+1 <= 6) Q[i+1][5] = mul(mul(vi, invs[i+1]), invs[i+2]); /* J^2 v */
    }
    for (int r = 0; r < 7; r++) {
        ulong M[36]; int k = 0;
        for (int rr = 0; rr < 7; rr++) if (rr != r) for (int j = 0; j < 6; j++) M[k++] = Q[rr][j];
        ulong d = det(M, 6);
        m[r] = (r % 2) ? nmod_neg(d, mod) : d;
    }
}

/* formal discriminant of a_0 + a_1 c + ... + a_6 c^6, up to a fixed nonzero constant */
static ulong disc6(const ulong *a)
{
    /* Sylvester matrix of P (deg 6) and P' (deg 5): 11 x 11, highest coefficient first. */
    ulong S[121]; memset(S, 0, sizeof S);
    ulong d[6]; for (int i = 0; i < 6; i++) d[i] = mul(a[i+1], red(i+1)); /* P' coefficients d_0..d_5 */
    for (int r = 0; r < 5; r++) for (int j = 0; j <= 6; j++) S[r*11 + r + j] = a[6-j];
    for (int r = 0; r < 6; r++) for (int j = 0; j <= 5; j++) S[(5+r)*11 + r + j] = d[5-j];
    /* first column is a_6 * (1,0,0,0,0,6,0,...): divide it out */
    S[0] = 1; S[5*11] = red(6);
    return det(S, 11);
}

typedef struct { int dk, dx; ulong *c; } bipoly; /* c[i*(dx+1)+j] coefficient of k^i x^j */
static bipoly Pin[6];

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

/* specialize k = k0: univariate in x */
static void spec(nmod_poly_t out, const bipoly *B, ulong k0)
{
    nmod_poly_zero(out);
    for (int j = 0; j <= B->dx; j++) {
        ulong s = 0;
        for (int i = B->dk; i >= 0; i--) s = add(mul(s, k0), B->c[i*(B->dx+1)+j]);
        nmod_poly_set_coeff_ui(out, j, s);
    }
}

static void init_invs(void) { for (int i = 1; i < 16; i++) invs[i] = inv(i % P); }

static void print_layers(nmod_poly_t H)
{
    printf("degree %ld\n", nmod_poly_degree(H));
    nmod_poly_factor_t fac; nmod_poly_factor_init(fac);
    nmod_poly_factor_squarefree(fac, H);
    long tot = 0;
    for (long i = 0; i < fac->num; i++) {
        printf("multiplicity %ld layer degree %ld\n", fac->exp[i], nmod_poly_degree(fac->p + i));
        tot += fac->exp[i] * nmod_poly_degree(fac->p + i);
    }
    printf("sum of multiplicity*degree %ld\n", tot);
    nmod_poly_factor_clear(fac);
}

static const char *Hout = NULL;
static void modeH(void)
{
    const int NX = 481, DC = 29, DG = 480; const long BOUND = 46820;
    long need = BOUND + 1;
    ulong *ks = malloc((need) * sizeof(ulong)), *hs = malloc((need) * sizeof(ulong));
    ulong xs[NX], ds[NX];
    for (int j = 0; j < NX; j++) xs[j] = j + 1;
    nmod_poly_t Ck, vk[6], g; nmod_poly_init(Ck, P); nmod_poly_init(g, P);
    for (int i = 1; i <= 5; i++) nmod_poly_init(vk[i], P);
    long cnt = 0, skipped = 0, dropg = 0;
    for (ulong k0 = 1; k0 < P && cnt < need; k0++) {
        spec(Ck, &Pin[0], k0);
        if (nmod_poly_degree(Ck) != DC) { skipped++; continue; }
        for (int i = 1; i <= 5; i++) spec(vk[i], &Pin[i], k0);
        ulong ik2 = inv(mul(k0, k0));
        for (int j = 0; j < NX; j++) {
            ulong v[6], m[7], a[7];
            for (int i = 1; i <= 5; i++) v[i] = nmod_poly_evaluate_nmod(vk[i], xs[j]);
            normal(v, m);
            for (int r = 0; r < 7; r++) a[r] = mul(mul(m[r], ik2), red(Kc[r]));
            ds[j] = disc6(a);
        }
        nmod_poly_interpolate_nmod_vec_fast(g, xs, ds, NX);
        long dg = nmod_poly_degree(g);
        ulong r;
        if (dg < 0) r = 0;
        else {
            r = nmod_poly_resultant(Ck, g);
            if (dg < DG) { dropg++; r = mul(r, nmod_pow_ui(nmod_poly_lead(Ck)[0], DG - dg, mod)); }
        }
        ks[cnt] = k0; hs[cnt] = r; cnt++;
    }
    if (cnt < need) { printf("not enough sample points\n"); exit(1); }
    printf("[M] p=%lu: %ld sample k with full C degree (skipped %ld; disc x-degree drops %ld)\n", P, cnt, skipped, dropg);
    nmod_poly_t H; nmod_poly_init(H, P);
    nmod_poly_interpolate_nmod_vec_fast(H, ks, hs, need);
    print_layers(H);
    if (Hout) { FILE *f = fopen(Hout, "w"); nmod_poly_fprint(f, H); fclose(f); }
}

/* ---- mode S: opposite-prefix test at the F_p-rational roots of the simple layer of H ---- */
static void disc_poly(nmod_poly_t g, ulong k0, nmod_poly_t vk[6])
{
    const int NX = 481; ulong xs[481], ds[481];
    ulong ik2 = inv(mul(k0, k0));
    for (int i = 1; i <= 5; i++) spec(vk[i], &Pin[i], k0);
    for (int j = 0; j < NX; j++) {
        ulong v[6], m[7], a[7]; xs[j] = j + 1;
        for (int i = 1; i <= 5; i++) v[i] = nmod_poly_evaluate_nmod(vk[i], xs[j]);
        normal(v, m);
        for (int r = 0; r < 7; r++) a[r] = mul(mul(m[r], ik2), red(Kc[r]));
        ds[j] = disc6(a);
    }
    nmod_poly_interpolate_nmod_vec_fast(g, xs, ds, NX);
}
static ulong fact(int n) { ulong r = 1; for (int i = 2; i <= n; i++) r = mul(r, i); return r; }

/* The two necessary equations of end_checks/README.md ("One univariate opposite-prefix test") in the
   double node G, from seven physical moments S[1..7]: F = DV - EU (degree <= 7), B = P^h(D,E) (degree <= 12). */
static void prefix_test(const ulong *S, long *pdF, long *pdB, long *pdg, nmod_poly_t a1)
{
    /* H_j(G) = S_{j+1} - G S_j, j = 1..6 */
    nmod_poly_t Hj[7]; for (int j = 1; j <= 6; j++) { nmod_poly_init(Hj[j], P); nmod_poly_set_coeff_ui(Hj[j], 0, S[j+1]); nmod_poly_set_coeff_ui(Hj[j], 1, nmod_neg(S[j], mod)); }
    /* P_jj = (-1)^jj det(M without column jj), M_{r,s} = H_{1+r+s}, r=0..2, s=0..3 */
    nmod_poly_t Pc[4], a2, a3;
    nmod_poly_init(a2, P); nmod_poly_init(a3, P);
    for (int jj = 0; jj < 4; jj++) {
        int cols[3], t = 0; for (int s = 0; s < 4; s++) if (s != jj) cols[t++] = s;
        nmod_poly_init(Pc[jj], P); nmod_poly_zero(Pc[jj]);
        int perm[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; int sgn[6] = {1,-1,-1,1,1,-1};
        for (int q = 0; q < 6; q++) {
        nmod_poly_mul(a1, Hj[1 + 0 + cols[perm[q][0]]], Hj[1 + 1 + cols[perm[q][1]]]);
        nmod_poly_mul(a2, a1, Hj[1 + 2 + cols[perm[q][2]]]);
        if (sgn[q] * ((jj % 2) ? -1 : 1) > 0) nmod_poly_add(Pc[jj], Pc[jj], a2); else nmod_poly_sub(Pc[jj], Pc[jj], a2);
        }
    }
    /* D = 2 sum P_j S_{j+4}/((j+3)(j+4)), E = sum P_j S_{j+3}/((j+2)(j+3)),
       U = 2 sum P_j H_{j+3}/(j+3),       V = sum P_j H_{j+2}/(j+2) */
    nmod_poly_t Dp, Ep, Up, Vp, Fp, Bp, pw;
    nmod_poly_init(Dp, P); nmod_poly_init(Ep, P); nmod_poly_init(Up, P); nmod_poly_init(Vp, P);
    nmod_poly_init(Fp, P); nmod_poly_init(Bp, P); nmod_poly_init(pw, P);
    for (int j = 0; j < 4; j++) {
        nmod_poly_scalar_mul_nmod(a1, Pc[j], mul(mul(2, S[j+4]), inv(mul(j+3, j+4)))); nmod_poly_add(Dp, Dp, a1);
        nmod_poly_scalar_mul_nmod(a1, Pc[j], mul(S[j+3], inv(mul(j+2, j+3)))); nmod_poly_add(Ep, Ep, a1);
        nmod_poly_mul(a2, Pc[j], Hj[j+3]); nmod_poly_scalar_mul_nmod(a2, a2, mul(2, inv(j+3))); nmod_poly_add(Up, Up, a2);
        nmod_poly_mul(a2, Pc[j], Hj[j+2]); nmod_poly_scalar_mul_nmod(a2, a2, inv(j+2)); nmod_poly_add(Vp, Vp, a2);
    }
    nmod_poly_mul(a1, Dp, Vp); nmod_poly_mul(a2, Ep, Up); nmod_poly_sub(Fp, a1, a2);
    for (int j = 0; j < 4; j++) {
        nmod_poly_one(pw);
        for (int q = 0; q < j; q++) nmod_poly_mul(pw, pw, Dp);
        for (int q = 0; q < 3 - j; q++) nmod_poly_mul(pw, pw, Ep);
        nmod_poly_mul(a3, pw, Pc[j]); nmod_poly_add(Bp, Bp, a3);
    }
    nmod_poly_gcd(a1, Fp, Bp);
    *pdF = nmod_poly_degree(Fp); *pdB = nmod_poly_degree(Bp); *pdg = nmod_poly_degree(a1);
}

static void modeS(const char *Hfile)
{
    nmod_poly_t H, sq, g, Ck, vk[6], tmp, Phi, dPhi, cg;
    nmod_poly_init(H, P); nmod_poly_init(sq, P); nmod_poly_init(g, P); nmod_poly_init(Ck, P);
    nmod_poly_init(tmp, P); nmod_poly_init(Phi, P); nmod_poly_init(dPhi, P); nmod_poly_init(cg, P);
    for (int i = 1; i <= 5; i++) nmod_poly_init(vk[i], P);
    FILE *f = fopen(Hfile, "r"); if (!nmod_poly_fread(f, H)) { printf("read error\n"); exit(2); } fclose(f);
    nmod_poly_factor_t fac; nmod_poly_factor_init(fac); nmod_poly_factor_squarefree(fac, H);
    int found = 0;
    for (long i = 0; i < fac->num; i++) if (fac->exp[i] == 1) { nmod_poly_set(sq, fac->p + i); found = 1; }
    if (!found) { printf("no simple layer\n"); exit(1); }
    nmod_poly_factor_t irr; nmod_poly_factor_init(irr); nmod_poly_factor(irr, sq);
    long hist[2000] = {0};
    for (long i = 0; i < irr->num; i++) hist[nmod_poly_degree(irr->p + i)]++;
    printf("[M] p=%lu simple layer degree %ld; irreducible factor degrees:", P, nmod_poly_degree(sq));
    for (int d = 1; d < 2000; d++) if (hist[d]) printf(" %dx%ld", d, hist[d]);
    printf("\n");
    long tested = 0, pass = 0;
    for (long i = 0; i < irr->num; i++) {
        if (nmod_poly_degree(irr->p + i) != 1) continue;
        ulong k0 = nmod_neg(nmod_poly_get_coeff_ui(irr->p + i, 0), mod);
        tested++;
        spec(Ck, &Pin[0], k0);
        disc_poly(g, k0, vk);
        nmod_poly_gcd(tmp, Ck, g);
        if (nmod_poly_degree(tmp) != 1) { printf("k=%lu: gcd(C,disc) degree %ld\n", k0, nmod_poly_degree(tmp)); continue; }
        ulong x0 = nmod_neg(nmod_poly_get_coeff_ui(tmp, 0), mod);
        /* outer coefficients and the sextic */
        ulong v[6], m[7];
        for (int j = 1; j <= 5; j++) v[j] = nmod_poly_evaluate_nmod(vk[j], x0);
        normal(v, m);
        nmod_poly_zero(Phi);
        for (int r = 0; r < 7; r++) nmod_poly_set_coeff_ui(Phi, r, mul(m[r], red(Kc[r])));
        nmod_poly_derivative(dPhi, Phi); nmod_poly_gcd(cg, Phi, dPhi);
        int ok = v[1] && v[5] && nmod_poly_degree(Phi) == 6 && nmod_poly_get_coeff_ui(Phi, 0) && nmod_poly_degree(cg) == 1;
        if (!ok) { printf("k=%lu x=%lu: outer/extreme/repeated-root test failed\n", k0, x0); continue; }
        ulong c0 = nmod_neg(nmod_poly_get_coeff_ui(cg, 0), mod);
        /* physical quintic f_i = v_i c^(5-i); reflected normal S_j = B(Jf, t'^j) = sum f_i i! j!/(i+j+2)! */
        ulong fi[6], S[8];
        for (int j = 1; j <= 5; j++) fi[j] = mul(v[j], nmod_pow_ui(c0, 5 - j, mod));
        for (int j = 1; j <= 7; j++) { S[j] = 0; for (int q = 1; q <= 5; q++) S[j] = add(S[j], mul(fi[q], mul(mul(fact(q), fact(j)), inv(fact(q + j + 2))))); }
        long dF, dB, dg; nmod_poly_t a1; nmod_poly_init(a1, P);
        prefix_test(S, &dF, &dB, &dg, a1);
        if (dF == 7 && dB == 12 && dg == 0) pass++;
        else printf("k=%lu x=%lu c=%lu: degrees %ld %ld gcd degree %ld\n", k0, x0, c0, dF, dB, dg);
        /* deletion control: each equation alone has a root over the algebraic closure (positive degree) */
    }
    printf("[M] p=%lu: %ld F_p-rational simple-layer points tested; %ld have unique x, unit outer and extreme coefficients, a unique repeated scale, and opposite-prefix equations of degrees 7 and 12 with gcd 1\n", P, tested, pass);
}

/* moving degree of the map (v_i)_{i in I}: Res_x(C, sum r_i v_i) at formal x-degrees 29 and 8 */
static void resultant_poly(nmod_poly_t R, const ulong *w)
{
    const int DC = 29, DV = 8; long bound = 48*DV + 29*14; long need = bound + 1;
    ulong *ks = malloc(need*sizeof(ulong)), *rs = malloc(need*sizeof(ulong));
    nmod_poly_t Ck, s, t; nmod_poly_init(Ck, P); nmod_poly_init(s, P); nmod_poly_init(t, P);
    long cnt = 0;
    for (ulong k0 = 1; k0 < P && cnt < need; k0++) {
        spec(Ck, &Pin[0], k0);
        if (nmod_poly_degree(Ck) != DC) continue;
        nmod_poly_zero(s);
        for (int i = 1; i <= 5; i++) if (w[i]) { spec(t, &Pin[i], k0); nmod_poly_scalar_mul_nmod(t, t, w[i]); nmod_poly_add(s, s, t); }
        long d = nmod_poly_degree(s); ulong r;
        if (d < 0) r = 0; else { r = nmod_poly_resultant(Ck, s); if (d < DV) r = mul(r, nmod_pow_ui(nmod_poly_lead(Ck)[0], DV - d, mod)); }
        ks[cnt] = k0; rs[cnt] = r; cnt++;
    }
    nmod_poly_interpolate_nmod_vec_fast(R, ks, rs, need);
    free(ks); free(rs);
}

static void modeD(ulong seed)
{
    flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, seed, seed+1);
    int dI[32];
    for (int I = 1; I < 32; I++) {
        int sz = __builtin_popcount(I);
        if (sz < 2) continue;
        ulong w1[6] = {0}, w2[6] = {0};
        for (int i = 1; i <= 5; i++) if (I & (1 << (i-1))) { w1[i] = 1 + n_randint(st, P-1); w2[i] = 1 + n_randint(st, P-1); }
        nmod_poly_t R1, R2, G; nmod_poly_init(R1, P); nmod_poly_init(R2, P); nmod_poly_init(G, P);
        resultant_poly(R1, w1); resultant_poly(R2, w2);
        nmod_poly_gcd(G, R1, R2);
        dI[I] = nmod_poly_degree(R1) - nmod_poly_degree(G);
        printf("subset ");
        for (int i = 1; i <= 5; i++) if (I & (1 << (i-1))) printf("%d", i);
        printf(" deg R1 %ld deg R2 %ld deg gcd %ld moving degree %d\n", nmod_poly_degree(R1), nmod_poly_degree(R2), nmod_poly_degree(G), dI[I]);
        fflush(stdout);
    }
}

static void modeE(ulong seed)
{
    flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, seed, seed+7);
    for (int I = 1; I < 32; I++) {
        ulong u[6];
        for (int i = 1; i <= 5; i++) u[i] = 1 + n_randint(st, P-1);
        /* D(s) has degree <= 60 in s; interpolate from 61 points */
        ulong ss[61], ds[61];
        for (int j = 0; j < 61; j++) {
            ulong s = j + 1, v[6], m[7], a[7];
            for (int i = 1; i <= 5; i++) v[i] = (I & (1 << (i-1))) ? mul(s, u[i]) : u[i];
            normal(v, m);
            for (int r = 0; r < 7; r++) a[r] = mul(m[r], red(Kc[r]));
            ss[j] = s; ds[j] = disc6(a);
        }
        nmod_poly_t D; nmod_poly_init(D, P);
        nmod_poly_interpolate_nmod_vec(D, ss, ds, 61);
        long o = 0; while (o <= nmod_poly_degree(D) && nmod_poly_get_coeff_ui(D, o) == 0) o++;
        int c1 = (I & 1) ? 10 : 0, c5 = (I & 16) ? 5 : 0;
        printf("subset ");
        for (int i = 1; i <= 5; i++) if (I & (1 << (i-1))) printf("%d", i);
        printf(" deg D(s) %ld ord_s D %ld e_I(D_*) %ld\n", nmod_poly_degree(D), o, o - c1 - c5);
    }
}

/* Controls for prefix_test: synthetic moments built from nodes c, Y, X and double node G as in the
   derivation (N_{j+1} - X N_j = Y^j - alpha c^j, H = N with H(Jh) = 0, S_{j+1} - G S_j = H_j, S(J^2 h) = 0,
   h = t (t - c/2)(t - c)(t - Y)(t - X)); G must be a common root. Then a random change of S_7. */
static void modeT(ulong seed)
{
    flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, seed, seed+3);
    for (int trial = 0; trial < 5; trial++) {
        ulong c = 1 + n_randint(st, P-1), Y = 1 + n_randint(st, P-1), X = 1 + n_randint(st, P-1), G = 1 + n_randint(st, P-1);
        ulong y = mul(Y, inv(c));
        ulong alpha = mul(mul(mul(y, y), y), add(sub(mul(6, mul(y, y)), mul(15, y)), 10));
        /* h coefficients h[1..5] */
        nmod_poly_t hp, l; nmod_poly_init(hp, P); nmod_poly_init(l, P);
        nmod_poly_set_coeff_ui(hp, 1, 1);
        ulong roots[4] = {mul(c, inv(2)), c, Y, X};
        for (int r = 0; r < 4; r++) { nmod_poly_zero(l); nmod_poly_set_coeff_ui(l, 1, 1); nmod_poly_set_coeff_ui(l, 0, nmod_neg(roots[r], mod)); nmod_poly_mul(hp, hp, l); }
        ulong h[8] = {0}; for (int i = 1; i <= 5; i++) h[i] = nmod_poly_get_coeff_ui(hp, i);
        /* N = N0 + N1 * e, with N1 the homogeneous solution (N_1 = 1, N_{j+1} = X N_j) */
        ulong N0[8] = {0}, N1[8] = {0}; N0[1] = 0; N1[1] = 1;
        for (int j = 1; j <= 5; j++) {
            ulong F = sub(nmod_pow_ui(Y, j, mod), mul(alpha, nmod_pow_ui(c, j, mod)));
            N0[j+1] = add(mul(X, N0[j]), F); N1[j+1] = mul(X, N1[j]);
        }
        /* H(Jh) = sum h_i N_{i+1}/(i+1) = 0 */
        ulong A0 = 0, A1 = 0;
        for (int i = 1; i <= 5; i++) { A0 = add(A0, mul(h[i], mul(N0[i+1], inv(i+1)))); A1 = add(A1, mul(h[i], mul(N1[i+1], inv(i+1)))); }
        if (!A1) continue;
        ulong e = nmod_neg(mul(A0, inv(A1)), mod), N[8];
        for (int j = 1; j <= 6; j++) N[j] = add(N0[j], mul(e, N1[j]));
        /* S = S0 + s * S1: S_{j+1} = G S_j + N_j */
        ulong S0[8] = {0}, S1[8] = {0}; S1[1] = 1;
        for (int j = 1; j <= 6; j++) { S0[j+1] = add(mul(G, S0[j]), N[j]); S1[j+1] = mul(G, S1[j]); }
        /* S(J^2 h) = sum h_i S_{i+2}/((i+1)(i+2)) = 0 */
        ulong B0 = 0, B1 = 0;
        for (int i = 1; i <= 5; i++) { ulong w = inv(mul(i+1, i+2)); B0 = add(B0, mul(h[i], mul(S0[i+2], w))); B1 = add(B1, mul(h[i], mul(S1[i+2], w))); }
        if (!B1) continue;
        ulong sv = nmod_neg(mul(B0, inv(B1)), mod), S[8];
        for (int j = 1; j <= 7; j++) S[j] = add(S0[j], mul(sv, S1[j]));
        long dF, dB, dg; nmod_poly_t g; nmod_poly_init(g, P);
        prefix_test(S, &dF, &dB, &dg, g);
        ulong gv = nmod_poly_evaluate_nmod(g, G);
        printf("[M] planted control %d: degrees %ld %ld, gcd degree %ld, gcd vanishes at the planted G: %s\n", trial, dF, dB, dg, gv ? "no" : "yes");
        S[7] = add(S[7], 1 + n_randint(st, P-1));
        prefix_test(S, &dF, &dB, &dg, g);
        printf("[M] perturbed S_7: degrees %ld %ld, gcd degree %ld\n", dF, dB, dg);
    }
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage\n"); return 2; }
    if (!strcmp(argv[1], "H")) { readfile(argv[2]); init_invs(); if (argc > 3) Hout = argv[3]; modeH(); }
    else if (!strcmp(argv[1], "T")) { P = strtoul(argv[2], 0, 10); nmod_init(&mod, P); init_invs(); modeT(strtoul(argv[3], 0, 10)); }
    else if (!strcmp(argv[1], "S")) { readfile(argv[2]); init_invs(); modeS(argv[3]); }
    else if (!strcmp(argv[1], "D")) { readfile(argv[2]); init_invs(); modeD(strtoul(argv[3], 0, 10)); }
    else if (!strcmp(argv[1], "E")) { P = strtoul(argv[2], 0, 10); nmod_init(&mod, P); init_invs(); modeE(strtoul(argv[3], 0, 10)); }
    return 0;
}
