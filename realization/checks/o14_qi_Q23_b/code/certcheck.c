/* Second check of o14_qi_E, 1.3 (d), (e): verify the mod-p cofactor certificates written by Singular's lift
 * (files of o14_qi_E, read-only) with own code: own parser of Singular's output, own dense polynomial
 * products mod p (no FLINT, no Nemo, no Singular).  The generators F are rebuilt from polys_in4.txt (written
 * by mk_input.py from the input files with the own Python parser), not taken from Singular.
 *
 *   certcheck POLYS Y GFILE TFILE            : G_j == sum_i F_i T[i,j] for F = (W, D, E, R1), all j
 *   certcheck POLYS z GFILE TFILE N          : same for Fz = (W, Dz, Ez, R1z, z^N)
 *   certcheck POLYS zstab TARGET_N TFILE N   : z^TARGET_N == sum_i Fz_i T[i] for Fz = (W, Dz, Ez, R1z, z^N)
 * T is read row by row (T[i,j] at position i*nG + j), as o14_qi_E's mk_lift.py writes it (comma-terminated).
 * Environment PERTURB=1: negative control (one coefficient of the last target changed).
 * Exit status 0 iff every identity holds.  Prints the number of cofactor terms and of term products.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#include <time.h>

#define P 1073741789ULL
typedef uint64_t u64;
typedef struct { int n; uint16_t (*e)[3]; u64 *c; } poly;

static u64 dec_mod(const char *s, const char *end) {
    u64 a = 0;
    for (; s < end; s++) a = (a * 10 + (u64)(*s - '0')) % P;
    return a;
}

/* parse one polynomial from [s, end) with variable names v[0..2] (single characters) */
static poly parse_poly(const char *s, const char *end, const char *v) {
    int cap = 16; poly p; p.n = 0; p.e = malloc(sizeof(uint16_t[3]) * cap); p.c = malloc(sizeof(u64) * cap);
    while (s < end && isspace((unsigned char)*s)) s++;
    if (end - s == 1 && *s == '0') return p;   /* zero polynomial */
    while (s < end) {
        int neg = 0;
        if (*s == '+') s++; else if (*s == '-') { neg = 1; s++; }
        u64 cf = 1; int e[3] = {0, 0, 0}; int seen = 0;
        for (;;) {
            if (s < end && isdigit((unsigned char)*s)) {
                const char *t = s; while (t < end && isdigit((unsigned char)*t)) t++;
                cf = cf * dec_mod(s, t) % P; s = t; seen = 1;
            } else if (s < end && (*s == v[0] || *s == v[1] || *s == v[2])) {
                int k = (*s == v[0]) ? 0 : (*s == v[1]) ? 1 : 2; s++;
                int ex = 1;
                if (s < end && *s == '^') { s++; ex = 0; if (!(s < end && isdigit((unsigned char)*s))) { fprintf(stderr, "bad exponent\n"); exit(2); } while (s < end && isdigit((unsigned char)*s)) { ex = ex * 10 + (*s - '0'); s++; } }
                e[k] += ex; seen = 1;
            } else { fprintf(stderr, "parse error at '%.20s'\n", s); exit(2); }
            if (s < end && *s == '*') { s++; continue; }
            break;
        }
        if (!seen) { fprintf(stderr, "empty term\n"); exit(2); }
        if (s < end && *s != '+' && *s != '-') { fprintf(stderr, "parse error (term end) at '%.20s'\n", s); exit(2); }
        for (int k = 0; k < 3; k++) if (e[k] > 60000) { fprintf(stderr, "exponent too large\n"); exit(2); }
        if (neg) cf = (P - cf) % P;
        if (p.n == cap) { cap *= 2; p.e = realloc(p.e, sizeof(uint16_t[3]) * cap); p.c = realloc(p.c, sizeof(u64) * cap); }
        p.e[p.n][0] = e[0]; p.e[p.n][1] = e[1]; p.e[p.n][2] = e[2]; p.c[p.n] = cf; p.n++;
    }
    return p;
}

static char *slurp(const char *path, size_t *len) {
    FILE *f = fopen(path, "rb"); if (!f) { perror(path); exit(2); }
    fseek(f, 0, SEEK_END); *len = (size_t)ftell(f); fseek(f, 0, SEEK_SET);
    char *b = malloc(*len + 1); if (fread(b, 1, *len, f) != *len) { fprintf(stderr, "read\n"); exit(2); } b[*len] = 0; fclose(f);
    return b;
}
/* split a file of comma-terminated polynomials (whitespace ignored) */
static poly *read_list(const char *path, const char *v, int *count) {
    size_t len; char *raw = slurp(path, &len);
    char *b = malloc(len + 1); size_t m = 0;
    for (size_t i = 0; i < len; i++) if (!isspace((unsigned char)raw[i])) b[m++] = raw[i];
    b[m] = 0; free(raw);
    int cap = 64, n = 0; poly *L = malloc(sizeof(poly) * cap);
    char *s = b, *e;
    while (*s) {
        e = strchr(s, ','); if (!e) e = s + strlen(s);
        if (e > s) {
            if (n == cap) { cap *= 2; L = realloc(L, sizeof(poly) * cap); }
            L[n++] = parse_poly(s, e, v);
        }
        s = (*e) ? e + 1 : e;
    }
    free(b); *count = n; return L;
}

/* F from polys_in4.txt: blocks W, D, R1, E with integer coefficients (exponents Y, c, b) */
static poly read_block(FILE *fp, const char *name) {
    char nm[16]; int n;
    if (fscanf(fp, "%15s %d", nm, &n) != 2 || strcmp(nm, name)) { fprintf(stderr, "expected %s\n", name); exit(2); }
    poly p; p.n = n; p.e = malloc(sizeof(uint16_t[3]) * n); p.c = malloc(sizeof(u64) * n);
    char buf[512];
    for (int i = 0; i < n; i++) {
        int a, b2, c2; if (fscanf(fp, "%d %d %d %511s", &a, &b2, &c2, buf) != 4) { fprintf(stderr, "read\n"); exit(2); }
        p.e[i][0] = a; p.e[i][1] = b2; p.e[i][2] = c2;
        const char *t = buf; int neg = 0; if (*t == '-') { neg = 1; t++; }
        u64 r = dec_mod(t, t + strlen(t)); p.c[i] = neg ? (P - r) % P : r;
    }
    return p;
}
static poly zchart(poly f) {   /* Y-exponent eY -> z-exponent dY - eY, dY = deg_Y over Z (all coefficients nonzero over Z) */
    int d = 0; for (int i = 0; i < f.n; i++) if (f.e[i][0] > d) d = f.e[i][0];
    poly g; g.n = f.n; g.e = malloc(sizeof(uint16_t[3]) * f.n); g.c = malloc(sizeof(u64) * f.n);
    for (int i = 0; i < f.n; i++) { g.e[i][0] = d - f.e[i][0]; g.e[i][1] = f.e[i][1]; g.e[i][2] = f.e[i][2]; g.c[i] = f.c[i]; }
    return g;
}
static poly monom(int a, int b, int c) { poly g; g.n = 1; g.e = malloc(sizeof(uint16_t[3])); g.c = malloc(sizeof(u64)); g.e[0][0] = a; g.e[0][1] = b; g.e[0][2] = c; g.c[0] = 1; return g; }
static void maxdeg(poly f, int *m) { for (int i = 0; i < f.n; i++) for (int k = 0; k < 3; k++) if (f.e[i][k] > m[k]) m[k] = f.e[i][k]; }

static u64 nprod = 0;
/* check G == sum_i F[i] * T[i] with a dense accumulator */
static int check_one(poly *F, poly **T, int nF, poly G) {
    int dF[3] = {0, 0, 0}, dT[3] = {0, 0, 0}, dG[3] = {0, 0, 0};
    for (int i = 0; i < nF; i++) { maxdeg(F[i], dF); maxdeg(*T[i], dT); }
    maxdeg(G, dG);
    int n0 = dF[0] + dT[0] + 1, n1 = dF[1] + dT[1] + 1, n2 = dF[2] + dT[2] + 1;
    if (dG[0] >= n0) n0 = dG[0] + 1; if (dG[1] >= n1) n1 = dG[1] + 1; if (dG[2] >= n2) n2 = dG[2] + 1;
    size_t sz = (size_t)n0 * n1 * n2;
    u64 *acc = calloc(sz, sizeof(u64)); if (!acc) { fprintf(stderr, "alloc\n"); exit(2); }
    for (int i = 0; i < nF; i++) {
        poly f = F[i], t = *T[i];
        for (int a = 0; a < f.n; a++) {
            u64 fc = f.c[a];
            for (int b = 0; b < t.n; b++) {
                size_t idx = ((size_t)(f.e[a][0] + t.e[b][0]) * n1 + (f.e[a][1] + t.e[b][1])) * n2 + (f.e[a][2] + t.e[b][2]);
                acc[idx] = (acc[idx] + fc * t.c[b]) % P;
            }
            nprod += (u64)t.n;
        }
    }
    for (int g = 0; g < G.n; g++) {
        size_t idx = ((size_t)G.e[g][0] * n1 + G.e[g][1]) * n2 + G.e[g][2];
        acc[idx] = (acc[idx] + P - G.c[g]) % P;
    }
    int ok = 1;
    for (size_t k = 0; k < sz; k++) if (acc[k]) { ok = 0; break; }
    free(acc);
    return ok;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 2; }
    FILE *fp = fopen(argv[1], "r"); if (!fp) { perror("polys"); return 2; }
    poly W = read_block(fp, "W"), D = read_block(fp, "D"), R1 = read_block(fp, "R1"), E = read_block(fp, "E"); fclose(fp);
    const char *mode = argv[2];
    poly F[5]; int nF; const char *v;
    if (!strcmp(mode, "Y")) { F[0] = W; F[1] = D; F[2] = E; F[3] = R1; nF = 4; v = "Ycb"; }
    else {
        int N = atoi(argv[5]);
        F[0] = zchart(W); F[1] = zchart(D); F[2] = zchart(E); F[3] = zchart(R1); F[4] = monom(N, 0, 0); nF = 5; v = "zcb";
    }
    clock_t t0 = clock();
    poly *G; int nG;
    if (!strcmp(mode, "zstab")) { G = malloc(sizeof(poly)); G[0] = monom(atoi(argv[3]), 0, 0); nG = 1; }
    else G = read_list(argv[3], v, &nG);
    int nT; poly *T = read_list(argv[4], v, &nT);
    if (getenv("PERTURB")) {   /* negative control: change one coefficient of the last target polynomial */
        poly *g = &G[nG - 1];
        if (g->n == 0) { fprintf(stderr, "cannot perturb\n"); return 2; }
        g->c[g->n - 1] = (g->c[g->n - 1] + 1) % P;
        printf("PERTURBED: last term of target %d changed by +1\n", nG);
    }
    /* zero entries of T are written as "0": parse_poly returns n = 0 for them */
    long tt = 0; for (int i = 0; i < nT; i++) tt += T[i].n;
    printf("mode %s: %d generators, %d target polynomials, %d cofactor entries (%ld terms), read in %.1f s\n",
           mode, nF, nG, nT, tt, (double)(clock() - t0) / CLOCKS_PER_SEC);
    if (nT != nF * nG) { printf("FAIL: cofactor count %d != %d * %d\n", nT, nF, nG); return 1; }
    int bad = 0;
    for (int j = 0; j < nG; j++) {
        poly *col[5]; for (int i = 0; i < nF; i++) col[i] = &T[i * nG + j];
        if (!check_one(F, col, nF, G[j])) { bad++; printf("identity FAILS for target %d\n", j + 1); }
    }
    printf("identities: %d of %d hold; %llu term products; %.1f s\n", nG - bad, nG, (unsigned long long)nprod, (double)(clock() - t0) / CLOCKS_PER_SEC);
    printf(bad ? "RESULT: FAIL\n" : "RESULT: ALL IDENTITIES HOLD\n");
    return bad ? 1 : 0;
}
