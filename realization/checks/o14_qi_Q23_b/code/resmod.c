/* Second check of o14_qi_E, Part 1: own modular computation of
 *   r   = det Syl_Y(D, R1; 3, 18)            in Z[c,b]
 *   u_b = det Syl_c(W, r; 21, 228)           in Z[b]
 *   u_c = det Syl_b(W, r; 21, 258)           in Z[c]
 * reduced modulo a prime q < 2^62, by evaluation and interpolation (no resultant library, no FLINT, no Nemo).
 * Determinants commute with specialization and reduction, so evaluating the formal-degree Sylvester
 * determinants at points and interpolating gives the reductions mod q (the interpolation degrees are the
 * proved bounds deg_c r <= 228, deg_b r <= 258, deg u_b <= 5418, deg u_c <= 10206, from bounds.py).
 * Formal-degree resultants are computed by a Euclidean recursion that handles vanishing leading
 * coefficients exactly (rules derived in NOTES.md, tested against Gaussian elimination in mode "selftest").
 *
 * Usage:  resmod selftest Q
 *         resmod ub  INPUT Q            -> u_b mod Q: degree, coefficient of b^5418
 *         resmod uc  INPUT Q [perturb]  -> u_c mod Q: degree, coefficient of c^7396, top nonzero index
 *         resmod ucprimes INPUT PRIMEFILE  -> u_c mod each prime of the file: degree, coefficient of c^7396
 * Arithmetic: Montgomery form with R = 2^64, Q odd, Q < 2^62.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 Q, QNEG, R2, ONE;

static inline u64 redc(u128 t) {
    u64 m = (u64)t * QNEG;
    u128 s = t + (u128)m * Q;     /* < 2^127 for Q < 2^62 */
    u64 u = (u64)(s >> 64);
    return u >= Q ? u - Q : u;
}
static inline u64 mm(u64 a, u64 b) { return redc((u128)a * b); }
static inline u64 ma(u64 a, u64 b) { u64 s = a + b; return s >= Q ? s - Q : s; }
static inline u64 ms(u64 a, u64 b) { return a >= b ? a - b : a + Q - b; }
static inline u64 mneg(u64 a) { return a ? Q - a : 0; }
static u64 tom(u64 x) { return mm(x % Q, R2); }
static u64 fromm(u64 x) { return redc((u128)x); }
static u64 mpow(u64 a, u64 e) { u64 r = ONE; while (e) { if (e & 1) r = mm(r, a); a = mm(a, a); e >>= 1; } return r; }
static u64 minv(u64 a) { if (!a) { fprintf(stderr, "inverse of 0\n"); exit(2); } return mpow(a, Q - 2); }

static void setmod(u64 q) {
    if (!(q & 1) || q >= (1ULL << 62) || q < 20011) { fprintf(stderr, "bad modulus\n"); exit(2); }
    Q = q;
    u64 inv = q;                       /* inverse of q mod 2^64 by Newton */
    for (int i = 0; i < 6; i++) inv *= 2 - q * inv;
    if (inv * q != 1) { fprintf(stderr, "inverse failed\n"); exit(2); }
    QNEG = (u64)0 - inv;
    u64 r1 = (u64)(((u128)1 << 64) % q);
    ONE = r1;
    R2 = (u64)((u128)r1 * r1 % q);
}

/* deterministic Miller-Rabin for 64-bit integers (first 12 prime bases), plain 128-bit arithmetic */
static u64 mulmod_plain(u64 a, u64 b, u64 n) { return (u64)((u128)a * b % n); }
static u64 powmod_plain(u64 a, u64 e, u64 n) { u64 r = 1; a %= n; while (e) { if (e & 1) r = mulmod_plain(r, a, n); a = mulmod_plain(a, a, n); e >>= 1; } return r; }
static int isprime64(u64 n) {
    static const u64 B[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n % B[i] == 0) return n == B[i]; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod_plain(B[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) { x = mulmod_plain(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

/* ---------- formal-degree resultant ----------
 * Res(f,g;m,n) = det of the Sylvester matrix (n rows of f, then m rows of g), f, g given by coefficient
 * arrays f[0..m], g[0..n] (index = degree).  Rules (NOTES.md):
 *   n = 0: g0^m;   m = 0: f0^n;
 *   f_m = 0: (-1)^n g_n Res(f,g;m-1,n);    g_n = 0: f_m Res(f,g;m,n-1);
 *   m < n: (-1)^(mn) Res(g,f;n,m);
 *   m >= n, g_n != 0: (-1)^(mn) g_n^(m-n+1) Res(g, f mod g; n, n-1).
 * f and g are overwritten (work arrays of size >= max(m,n)+1). */
static u64 res_formal(u64 *f, int m, u64 *g, int n) {
    u64 acc = ONE;
    for (;;) {
        if (n == 0) return mm(acc, mpow(g[0], (u64)m));
        if (m == 0) return mm(acc, mpow(f[0], (u64)n));
        if (f[m] == 0) {
            if (g[n] == 0) return 0;
            acc = mm(acc, (n & 1) ? mneg(g[n]) : g[n]);
            m--; continue;
        }
        if (g[n] == 0) { acc = mm(acc, f[m]); n--; continue; }
        if (m < n) {
            u64 *t = f; f = g; g = t; int ti = m; m = n; n = ti;
            if ((m & 1) && (n & 1)) acc = mneg(acc);
            continue;
        }
        /* m >= n, g[n] != 0: f <- f mod g (in place) */
        u64 gi = minv(g[n]);
        for (int k = m; k >= n; k--) {
            if (f[k] == 0) continue;
            u64 t = mm(f[k], gi);
            for (int j = 0; j <= n; j++) f[k - n + j] = ms(f[k - n + j], mm(t, g[j]));
        }
        if ((m & 1) && (n & 1)) acc = mneg(acc);
        acc = mm(acc, mpow(g[n], (u64)(m - n + 1)));
        /* new pair (g, rem) with formal degrees (n, n-1): rem = f[0..n-1] */
        u64 *t = f; f = g; g = t; m = n; n = n - 1;
    }
}

/* determinant by Gaussian elimination (for the self-test) */
static u64 det_gauss(u64 *A, int N) {
    u64 d = ONE;
    for (int c = 0; c < N; c++) {
        int piv = -1;
        for (int r = c; r < N; r++) if (A[r * N + c]) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != c) { for (int k = 0; k < N; k++) { u64 t = A[c * N + k]; A[c * N + k] = A[piv * N + k]; A[piv * N + k] = t; } d = mneg(d); }
        d = mm(d, A[c * N + c]);
        u64 iv = minv(A[c * N + c]);
        for (int r = c + 1; r < N; r++) {
            if (!A[r * N + c]) continue;
            u64 t = mm(A[r * N + c], iv);
            for (int k = c; k < N; k++) A[r * N + k] = ms(A[r * N + k], mm(t, A[c * N + k]));
        }
    }
    return d;
}
static u64 res_sylvester(const u64 *f, int m, const u64 *g, int n) {
    int N = m + n;
    if (N == 0) return ONE;
    u64 *A = calloc((size_t)N * N, sizeof(u64));
    for (int i = 0; i < n; i++) for (int k = 0; k <= m; k++) A[i * N + i + k] = f[m - k];
    for (int i = 0; i < m; i++) for (int k = 0; k <= n; k++) A[(n + i) * N + i + k] = g[n - k];
    u64 d = det_gauss(A, N);
    free(A);
    return d;
}

/* interpolation at x = 0..N: values y[0..N] -> monomial coefficients (in place), inverse table iv[1..N] */
static void interp(u64 *y, int N, const u64 *iv) {
    for (int j = 1; j <= N; j++)
        for (int i = N; i >= j; i--) y[i] = mm(ms(y[i], y[i - 1]), iv[j]);
    /* Newton form with nodes 0..N-1 -> monomial: p = y[N]; p = p*(x - i) + y[i] */
    u64 *p = calloc((size_t)N + 1, sizeof(u64));
    p[0] = y[N]; int d = 0;
    for (int i = N - 1; i >= 0; i--) {
        u64 xi = tom((u64)i);
        /* p <- p*(x - xi) + y[i] */
        p[d + 1] = p[d];
        for (int k = d; k >= 1; k--) p[k] = ms(p[k - 1], mm(xi, p[k]));
        p[0] = ma(mneg(mm(xi, p[0])), y[i]);
        d++;
    }
    memcpy(y, p, ((size_t)N + 1) * sizeof(u64));
    free(p);
}

/* ---------- input ---------- */
#define DY 3
#define DC 6
#define DB 9
#define RY 18
#define RC 40
#define RB 44
#define WC 21
#define WB 21
typedef struct { int n; int (*e)[3]; char **cf; } poly_t;
static poly_t PW, PD, PR;

static void read_poly(FILE *fp, const char *name, poly_t *P) {
    char nm[16]; int n;
    if (fscanf(fp, "%15s %d", nm, &n) != 2 || strcmp(nm, name)) { fprintf(stderr, "expected %s\n", name); exit(2); }
    P->n = n; P->e = malloc(sizeof(int[3]) * n); P->cf = malloc(sizeof(char *) * n);
    char buf[512];
    for (int i = 0; i < n; i++) {
        if (fscanf(fp, "%d %d %d %511s", &P->e[i][0], &P->e[i][1], &P->e[i][2], buf) != 4) { fprintf(stderr, "read error\n"); exit(2); }
        P->cf[i] = strdup(buf);
    }
}
static u64 dec_mod(const char *s) {     /* signed decimal string mod Q (plain residue) */
    int neg = 0; if (*s == '-') { neg = 1; s++; } else if (*s == '+') s++;
    u64 acc = 0;
    for (; *s; s++) { if (*s < '0' || *s > '9') { fprintf(stderr, "bad digit\n"); exit(2); } acc = (u64)(((u128)acc * 10 + (u64)(*s - '0')) % Q); }
    return neg ? (acc ? Q - acc : 0) : acc;
}
static u64 Wm[WC + 1][WB + 1], Dm[DY + 1][DC + 1][DB + 1], Rm[RY + 1][RC + 1][RB + 1];
static int perturb = 0;
static void reduce_inputs(void) {
    memset(Wm, 0, sizeof Wm); memset(Dm, 0, sizeof Dm); memset(Rm, 0, sizeof Rm);
    for (int i = 0; i < PW.n; i++) { int *e = PW.e[i]; if (e[0] || e[1] > WC || e[2] > WB) { fprintf(stderr, "W degree\n"); exit(2); } Wm[e[1]][e[2]] = ma(Wm[e[1]][e[2]], tom(dec_mod(PW.cf[i]))); }
    for (int i = 0; i < PD.n; i++) { int *e = PD.e[i]; if (e[0] > DY || e[1] > DC || e[2] > DB) { fprintf(stderr, "D degree\n"); exit(2); } Dm[e[0]][e[1]][e[2]] = ma(Dm[e[0]][e[1]][e[2]], tom(dec_mod(PD.cf[i]))); }
    for (int i = 0; i < PR.n; i++) { int *e = PR.e[i]; if (e[0] > RY || e[1] > RC || e[2] > RB) { fprintf(stderr, "R1 degree\n"); exit(2); } Rm[e[0]][e[1]][e[2]] = ma(Rm[e[0]][e[1]][e[2]], tom(dec_mod(PR.cf[i]))); }
    if (perturb) Wm[WC][0] = ma(Wm[WC][0], ONE);   /* positive control: W + c^21 */
}

/* ---------- u_c mod Q ---------- */
#define NB 258      /* deg_b r bound */
#define NUC 10206   /* deg_c u_c bound */
#define NC 228      /* deg_c r bound */
#define NUB 5418    /* deg_b u_b bound */
static u64 *invtab(int N) { u64 *iv = malloc(sizeof(u64) * (N + 1)); iv[0] = 0; for (int j = 1; j <= N; j++) iv[j] = minv(tom((u64)j)); return iv; }

static u64 *compute_uc(void) {
    u64 *iv = invtab(NUC);
    u64 *u = malloc(sizeof(u64) * (NUC + 1));
    static u64 Rb[RY + 1][RB + 1], Db[DY + 1][DB + 1];
    u64 rv[NB + 1], fw[NB + 2], gw[NB + 2], cp[RC + 1], dY[RY + 2], rY[RY + 2];
    for (int c0 = 0; c0 <= NUC; c0++) {
        cp[0] = ONE; u64 cm = tom((u64)c0);
        for (int a = 1; a <= RC; a++) cp[a] = mm(cp[a - 1], cm);
        for (int k = 0; k <= RY; k++) for (int j = 0; j <= RB; j++) { u64 s = 0; for (int a = 0; a <= RC; a++) if (Rm[k][a][j]) s = ma(s, mm(Rm[k][a][j], cp[a])); Rb[k][j] = s; }
        for (int k = 0; k <= DY; k++) for (int j = 0; j <= DB; j++) { u64 s = 0; for (int a = 0; a <= DC; a++) s = ma(s, mm(Dm[k][a][j], cp[a])); Db[k][j] = s; }
        for (int b0 = 0; b0 <= NB; b0++) {
            u64 bm = tom((u64)b0);
            for (int k = 0; k <= RY; k++) { u64 s = Rb[k][RB]; for (int j = RB - 1; j >= 0; j--) s = ma(mm(s, bm), Rb[k][j]); rY[k] = s; }
            for (int k = 0; k <= DY; k++) { u64 s = Db[k][DB]; for (int j = DB - 1; j >= 0; j--) s = ma(mm(s, bm), Db[k][j]); dY[k] = s; }
            rv[b0] = res_formal(dY, DY, rY, RY);
        }
        interp(rv, NB, iv);                       /* r(c0, b), b-degree <= 258 */
        for (int j = 0; j <= WB; j++) { u64 s = 0; for (int a = 0; a <= WC; a++) s = ma(s, mm(Wm[a][j], cp[a])); fw[j] = s; }
        memcpy(gw, rv, sizeof(u64) * (NB + 1));
        u[c0] = res_formal(fw, WB, gw, NB);
    }
    interp(u, NUC, iv);
    free(iv);
    return u;
}

static u64 *compute_ub(void) {
    u64 *iv = invtab(NUB);
    u64 *u = malloc(sizeof(u64) * (NUB + 1));
    static u64 Rc[RY + 1][RC + 1], Dc[DY + 1][DC + 1];
    u64 rv[NC + 1], fw[NC + 2], gw[NC + 2], bp[RB + 1], dY[RY + 2], rY[RY + 2];
    for (int b0 = 0; b0 <= NUB; b0++) {
        bp[0] = ONE; u64 bm = tom((u64)b0);
        for (int j = 1; j <= RB; j++) bp[j] = mm(bp[j - 1], bm);
        for (int k = 0; k <= RY; k++) for (int a = 0; a <= RC; a++) { u64 s = 0; for (int j = 0; j <= RB; j++) if (Rm[k][a][j]) s = ma(s, mm(Rm[k][a][j], bp[j])); Rc[k][a] = s; }
        for (int k = 0; k <= DY; k++) for (int a = 0; a <= DC; a++) { u64 s = 0; for (int j = 0; j <= DB; j++) s = ma(s, mm(Dm[k][a][j], bp[j])); Dc[k][a] = s; }
        for (int c0 = 0; c0 <= NC; c0++) {
            u64 cm = tom((u64)c0);
            for (int k = 0; k <= RY; k++) { u64 s = Rc[k][RC]; for (int a = RC - 1; a >= 0; a--) s = ma(mm(s, cm), Rc[k][a]); rY[k] = s; }
            for (int k = 0; k <= DY; k++) { u64 s = Dc[k][DC]; for (int a = DC - 1; a >= 0; a--) s = ma(mm(s, cm), Dc[k][a]); dY[k] = s; }
            rv[c0] = res_formal(dY, DY, rY, RY);
        }
        interp(rv, NC, iv);                       /* r(c, b0), c-degree <= 228 */
        for (int a = 0; a <= WC; a++) { u64 s = 0; for (int j = 0; j <= WB; j++) s = ma(s, mm(Wm[a][j], bp[j])); fw[a] = s; }
        memcpy(gw, rv, sizeof(u64) * (NC + 1));
        u[b0] = res_formal(fw, WC, gw, NC);
    }
    interp(u, NUB, iv);
    free(iv);
    return u;
}

static int topdeg(const u64 *u, int N) { for (int k = N; k >= 0; k--) if (u[k]) return k; return -1; }
static u64 checksum(const u64 *u, int N) {   /* value of the polynomial at 12345 (plain residue) */
    u64 s = 0, x = tom(12345); for (int k = N; k >= 0; k--) s = ma(mm(s, x), u[k]);
    return fromm(s);
}

/* ---------- self-test ---------- */
static u64 rng = 88172645463325252ULL;
static u64 xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static void selftest(void) {
    int bad = 0, tot = 0, zl = 0;
    for (int t = 0; t < 4000; t++) {
        int m = (int)(xr() % 9), n = (int)(xr() % 9);
        u64 f[12], g[12], f2[12], g2[12];
        for (int i = 0; i <= m; i++) f[i] = (xr() % 4 == 0) ? 0 : tom(xr() % Q);
        for (int i = 0; i <= n; i++) g[i] = (xr() % 4 == 0) ? 0 : tom(xr() % Q);
        if (xr() % 3 == 0) f[m] = 0;
        if (xr() % 3 == 0) g[n] = 0;
        if (xr() % 5 == 0 && m >= 2) f[m - 1] = 0;
        if (!f[m] || !g[n]) zl++;
        memcpy(f2, f, sizeof f); memcpy(g2, g, sizeof g);
        u64 a = res_sylvester(f, m, g, n), b = res_formal(f2, m, g2, n);
        tot++; if (a != b) { bad++; if (bad < 5) printf("mismatch m=%d n=%d\n", m, n); }
    }
    printf("selftest res_formal vs Sylvester determinant: %d cases (%d with a vanishing formal leading coefficient), %d mismatches\n", tot, zl, bad);
    /* interpolation */
    int N = 300; u64 *y = malloc(sizeof(u64) * (N + 1)), *c = malloc(sizeof(u64) * (N + 1)); u64 *iv = invtab(N); int ib = 0;
    for (int i = 0; i <= N; i++) c[i] = tom(xr() % Q);
    for (int x = 0; x <= N; x++) { u64 xm = tom((u64)x), s = c[N]; for (int i = N - 1; i >= 0; i--) s = ma(mm(s, xm), c[i]); y[x] = s; }
    interp(y, N, iv);
    for (int i = 0; i <= N; i++) if (y[i] != c[i]) ib++;
    printf("selftest interpolation (degree %d): %d coefficient mismatches\n", N, ib);
    /* Montgomery round trip */
    int mb = 0; for (int i = 0; i < 1000; i++) { u64 a = xr() % Q, b = xr() % Q; if (fromm(mm(tom(a), tom(b))) != mulmod_plain(a, b, Q)) mb++; }
    printf("selftest Montgomery products: %d mismatches of 1000\n", mb);
    if (bad || ib || mb) { printf("SELFTEST FAILED\n"); exit(1); }
    printf("SELFTEST OK\n");
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 2; }
    if (!strcmp(argv[1], "selftest")) { setmod(strtoull(argv[2], 0, 10)); selftest(); return 0; }
    FILE *fp = fopen(argv[2], "r"); if (!fp) { perror("input"); return 2; }
    read_poly(fp, "W", &PW); read_poly(fp, "D", &PD); read_poly(fp, "R1", &PR); fclose(fp);
    if (!strcmp(argv[1], "ub") || !strcmp(argv[1], "uc")) {
        u64 q = strtoull(argv[3], 0, 10);
        if (!isprime64(q)) { fprintf(stderr, "not prime\n"); return 2; }
        perturb = (argc > 4 && !strcmp(argv[4], "perturb"));
        setmod(q); reduce_inputs();
        clock_t t0 = clock();
        if (argv[1][1] == 'b') {
            u64 *u = compute_ub();
            printf("u_b mod %llu: degree %d, coefficient of b^5418 = %llu (negative: %llu), checksum %llu, %.1f s\n",
                   (unsigned long long)q, topdeg(u, NUB), (unsigned long long)fromm(u[NUB]), (unsigned long long)fromm(mneg(u[NUB])),
                   (unsigned long long)checksum(u, NUB), (double)(clock() - t0) / CLOCKS_PER_SEC);
        } else {
            u64 *u = compute_uc();
            printf("u_c mod %llu%s: degree %d, coefficient of c^7396 = %llu (negative: %llu), checksum %llu, %.1f s\n",
                   (unsigned long long)q, perturb ? " (PERTURBED W + c^21)" : "", topdeg(u, NUC), (unsigned long long)fromm(u[7396]),
                   (unsigned long long)fromm(mneg(u[7396])), (unsigned long long)checksum(u, NUC), (double)(clock() - t0) / CLOCKS_PER_SEC);
        }
        return 0;
    }
    if (!strcmp(argv[1], "ucprimes")) {          /* primes read from a file, one per line */
        FILE *pf = fopen(argv[3], "r"); if (!pf) { perror("primes"); return 2; }
        unsigned long long qq;
        while (fscanf(pf, "%llu", &qq) == 1) {
            u64 q = (u64)qq;
            if (!isprime64(q)) { fprintf(stderr, "not prime: %llu\n", qq); return 2; }
            setmod(q); reduce_inputs();
            clock_t t0 = clock();
            u64 *u = compute_uc();
            printf("q %llu deg %d c7396 %llu %.1f\n", qq, topdeg(u, NUC), (unsigned long long)fromm(u[7396]), (double)(clock() - t0) / CLOCKS_PER_SEC);
            fflush(stdout);
            free(u);
        }
        fclose(pf);
        printf("DONE\n");
        return 0;
    }
    fprintf(stderr, "unknown mode\n"); return 2;
}
