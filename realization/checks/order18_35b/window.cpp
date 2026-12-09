// window.cpp P [noexch] [noE] [no20]: exhaustive check modulo P of the logic of order18_35/NOTES.md, Sections 4 to 6 (both ends on the stages 16..20).  Own program.
// One end, data on the stages 16..20 (here 0..4): nodes c_j, entries a_ji, columns u, B, numbers ka, b, rh.  Only the following facts from Section 3 are used, none of the types of Sections 4 to 6:
//   (R3)  c B = 2 AB + ka c u - b u - rh Au;   Zu = ZB = 0  (Z = A^2-CA+AC);   u_16 != 0;   if b = 0 then 2ka-rh != 0;
//   (T)   the rows (B, u, cu, AB, Au)_j of the stages 16..19 are independent (drops), the row of stage 20 depends on them (T_8(20) = T_8(19) = <h>);
//   (E)   some w = x+Cy+Az, x, y, z in T_8(16), with a coefficient != 0 of B in x, is 0 at 17..20 (w = e_35).
// B -> B+const u makes ka = 0.  Scaling of the stages: first nonzero entry of (a_j., u_j, B_j) is 1.  Scaling t: c_16 in {0,1}; the nodes are multiplied by all numbers afterwards (the conditions of one end are homogeneous).
// For every solution h is compared with the three forms: X1 (b != 0, h = AB-mu Au, 3mu = ka+rh, mu != ka), X2 (b = 0, h = A nu), X3 (b = 0, h = (C-const)nu).
// Signature = (nodes c_16..c_20, set of couplings).  NX = signatures of solutions that have none of the three forms.
// Both ends: the other end sees the nodes 1-c and the reversed transposed couplings.  A method needs a signature s with s in NX and reflected s in NX (otherwise one end has the form X1, X2 or X3),
// and the same for every signature reached by exchanging uncoupled neighbors.  The program prints the number of signatures that satisfy all this (claim: 0).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <set>
#include <string>
#include <algorithm>
using namespace std; typedef unsigned char u8; typedef long long ll;
static int P, inv_[64]; static bool useE = true, use20 = true, exch = true;
static int c[5], a[5][5], u[5], B[5], p[5], r[5], b, rh; static int E[5][5]; static ll nsol, nx1, nx2, nx3, nnx; static vector<u8> NX, ALL; static int cpl;
static ll N5; static set<string> typesN, typesZ; static int BIT[5][5];
static inline int md(ll x) { x %= P; return x < 0 ? x+P : x; }
struct Ech { int m, n; int v[5][12]; int lead[5]; };                       // rows in echelon form
static bool addrow(Ech &e, const int *w) { int t[12]; for (int i = 0; i < e.n; i++) t[i] = w[i];
    for (int k = 0; k < e.m; k++) { int f = t[e.lead[k]]; if (f) for (int i = 0; i < e.n; i++) t[i] = (t[i]+(P-f)*e.v[k][i])%P; }
    int l = 0; while (l < e.n && !t[l]) l++; if (l == e.n) return false; int f = inv_[t[l]]; for (int i = 0; i < e.n; i++) e.v[e.m][i] = t[i]*f%P;
    e.lead[e.m++] = l; return true; }
static int T16[4][5];                                                       // basis of T_8(16): coefficient vectors orthogonal to E[0]
static void mkT() { int l = 0; while (!E[0][l]) l++; int k = 0; for (int i = 0; i < 5; i++) if (i != l) { for (int j = 0; j < 5; j++) T16[k][j] = 0; T16[k][i] = 1; T16[k][l] = (P-E[0][i]*inv_[E[0][l]]%P)%P; k++; } }
static bool condE(int m) {                                                  // (E) for the stages 17..16+m
    int val[5][4]; for (int j = 0; j <= m; j++) for (int k = 0; k < 4; k++) { int s = 0; for (int i = 0; i < 5; i++) s += E[j][i]*T16[k][i]; val[j][k] = s%P; }
    Ech e; e.m = 0; e.n = 12; int w[12];
    for (int j = 1; j <= m; j++) { for (int k = 0; k < 4; k++) { w[k] = val[j][k]; w[4+k] = c[j]*val[j][k]%P; int s = 0; for (int i = 1; i < j; i++) s += a[j][i]*val[i][k]; w[8+k] = s%P; } addrow(e, w); }
    for (int k = 0; k < 4; k++) { w[k] = T16[k][0]; w[4+k] = w[8+k] = 0; } return addrow(e, w); }
static void type3() { char s[160]; auto nm = [&](int j) { return c[j] == 0 ? string("0") : c[j] == c[0] ? string("z") : (j == 2 && c[2] == c[1]) ? string("y") : j == 1 ? string("y") : string("x"); };
    auto nu = [&](int j) { return b ? string("") : B[j] ? string("*") : string("o"); };            // b = 0: nu = B (ka = 0) is 0 (o) or not (*)
    snprintf(s, 160, "nodes %s%s %s%s %s%s  couplings%s%s%s", nm(0).c_str(), nu(0).c_str(), nm(1).c_str(), nu(1).c_str(), nm(2).c_str(), nu(2).c_str(), a[1][0] ? " 17-16" : "", a[2][0] ? " 18-16" : "", a[2][1] ? " 18-17" : ""); (b ? typesN : typesZ).insert(s); }
static void finish() { nsol++; Ech e; e.m = 0; e.n = 5; for (int j = 0; j < 4; j++) addrow(e, E[j]);
    // h: null vector of the four rows
    bool piv[5] = {0}; for (int k = 0; k < 4; k++) piv[e.lead[k]] = 1; int f = 0; while (piv[f]) f++; int h[5] = {0}; h[f] = 1;
    for (int k = 3; k >= 0; k--) { int s = 0; for (int i = 0; i < 5; i++) if (i != e.lead[k]) s += e.v[k][i]*h[i]; h[e.lead[k]] = (P-s%P)%P; }
    type3(); bool x = false;
    if (b) { if (!h[0] && !h[1] && !h[2] && h[3]) { int mu = (P-h[4])%P*inv_[h[3]]%P; if (mu && 3*mu%P == rh) { x = true; nx1++; } } }
    else if (!h[1] && !h[2] && h[3]) { if (!h[0] && !h[4]) { x = true; nx2++; } else if ((2*h[4]+rh*h[3])%P == 0) { x = true; nx3++; } }
    if (!x) nnx++;
    int s = 0; for (int j = 1; j < 5; j++) for (int i = 0; i < j; i++) if (a[j][i]) s |= 1 << BIT[j][i];
    for (int l = 1; l < P; l++) { ll k = 0; for (int j = 0; j < 5; j++) k = k*P+c[j]*l%P; k = k*1024+s; ALL[k] = 1; if (!x) NX[k] = 1; if (c[0] == 0 && 0) break; } }
static void stage(int j, const Ech &e0) {
    if (j == 5) { finish(); return; }
    int tot = 1; for (int i = 0; i < j; i++) tot *= P;
    for (int q = 0; q < tot; q++) { int x = q, first = 0; for (int i = 0; i < j; i++) { a[j][i] = x%P; x /= P; if (!first) first = a[j][i]; } if (first > 1) continue;
        ll pj = 0, rj = 0, A2u = 0, A2B = 0, ACu = 0, ACB = 0; for (int i = 0; i < j; i++) if (a[j][i]) { pj += a[j][i]*u[i]; rj += a[j][i]*B[i]; A2u += a[j][i]*p[i]; A2B += a[j][i]*r[i]; ACu += a[j][i]*c[i]*u[i]; ACB += a[j][i]*c[i]*B[i]; }
        pj %= P; rj %= P; int zu = (A2u+ACu)%P, zB = (A2B+ACB)%P; p[j] = pj; r[j] = rj;
        int lo = 0, hi = P-1; if (pj) lo = hi = zu*inv_[pj]%P; else { if (zu) continue; if (rj) lo = hi = zB*inv_[rj]%P; }   // Zu = 0: c p = zu
        for (int cj = lo; cj <= hi; cj++) { if ((cj*rj-zB)%P) continue; c[j] = cj; int rhs = md(2*rj-(ll)rh*pj);
            for (int uj = 0; uj < P; uj++) { if (!first && uj > 1) break;
                int t = md(rhs-(ll)b*uj), B0 = 0, B1 = P-1; if (cj) B0 = B1 = t*inv_[cj]%P; else if (t) continue;              // c B = 2r - b u - rh p
                for (int Bj = B0; Bj <= B1; Bj++) { if (!first && !uj && Bj > 1) break; u[j] = uj; B[j] = Bj;
                    E[j][0] = Bj; E[j][1] = uj; E[j][2] = cj*uj%P; E[j][3] = rj; E[j][4] = pj; Ech e = e0; bool nw = addrow(e, E[j]);
                    if (j < 4 ? !nw : (use20 && nw)) continue; if (useE && !condE(j)) continue; stage(j+1, e); } } } } }
static ll enc(const int *n, int s) { ll k = 0; for (int j = 0; j < 5; j++) k = k*P+n[j]; return k*1024+s; }
static void dec(ll k, int *n, int &s) { s = k%1024; k /= 1024; for (int j = 4; j >= 0; j--) { n[j] = k%P; k /= P; } }
static ll refl(ll k) { int n[5], s, m[5], t = 0; dec(k, n, s); for (int j = 0; j < 5; j++) m[j] = (1-n[4-j]+P)%P; for (int j = 1; j < 5; j++) for (int i = 0; i < j; i++) if (s >> BIT[j][i] & 1) t |= 1 << BIT[4-i][4-j]; return enc(m, t); }
static ll swp(ll k, int i) { int n[5], s, t = 0; dec(k, n, s); if (s >> BIT[i+1][i] & 1) return -1; swap(n[i], n[i+1]); auto q = [&](int x) { return x == i ? i+1 : x == i+1 ? i : x; };
    for (int j = 1; j < 5; j++) for (int l = 0; l < j; l++) if (s >> BIT[j][l] & 1) { int x = q(j), y = q(l); t |= 1 << BIT[max(x, y)][min(x, y)]; } return enc(n, t); }
static ll count(const vector<u8> &v) { ll s = 0; for (u8 x : v) s += x; return s; }
static ll close_(vector<u8> &G) { if (exch) for (bool ch = true; ch; ) { ch = false; for (ll k = 0; k < N5; k++) if (G[k]) for (int i = 0; i < 4; i++) { ll q = swp(k, i); if (q >= 0 && !G[q]) { G[k] = 0; ch = true; break; } } } return count(G); }
static void show(const vector<u8> &G, int m) { for (ll k = 0; k < N5 && m; k++) if (G[k]) { int n[5], s; dec(k, n, s); printf("     nodes %d %d %d %d %d  couplings", n[0], n[1], n[2], n[3], n[4]); for (int j = 1; j < 5; j++) for (int i = 0; i < j; i++) if (s >> BIT[j][i] & 1) printf(" %d-%d", 16+j, 16+i); puts(""); m--; } }
int main(int ac, char **av) { P = atoi(av[1]); for (int i = 2; i < ac; i++) { if (!strcmp(av[i], "noexch")) exch = false; if (!strcmp(av[i], "noE")) useE = false; if (!strcmp(av[i], "no20")) use20 = false; }
    for (int i = 1; i < P; i++) for (int j = 1; j < P; j++) if (i*j%P == 1) inv_[i] = j; int nb = 0; for (int j = 1; j < 5; j++) for (int i = 0; i < j; i++) BIT[j][i] = nb++;
    N5 = 1024; for (int i = 0; i < 5; i++) N5 *= P; NX.assign(N5, 0); ALL.assign(N5, 0);
    for (b = 0; b < P; b++) for (rh = 0; rh < P; rh++) { if (!b && !rh) continue;
        for (c[0] = 0; c[0] < 2; c[0]++) { u[0] = 1; p[0] = r[0] = 0; for (B[0] = 0; B[0] < P; B[0]++) { if ((c[0]*B[0]+b)%P) continue;
            E[0][0] = B[0]; E[0][1] = 1; E[0][2] = c[0]; E[0][3] = E[0][4] = 0; mkT(); Ech e; e.m = 0; e.n = 5; addrow(e, E[0]); stage(1, e); } } }
    printf("P = %d%s%s%s\n one end: solutions (up to scaling) %lld:  X1 %lld  X2 %lld  X3 %lld  none of the three forms %lld;  signatures %lld, without X-form %lld\n", P, exch ? "" : "  NO EXCHANGES", useE ? "" : "  WITHOUT (E)", use20 ? "" : "  WITHOUT T_8(20) != 0", nsol, nx1, nx2, nx3, nnx, count(ALL), count(NX));
    printf(" stages 16, 17, 18, b != 0: (z = c_16, y = c_17, x = another node)\n"); for (auto &s : typesN) printf("     %s\n", s.c_str());
    printf(" stages 16, 17, 18, b = 0: (o: nu = 0, *: nu != 0)\n"); for (auto &s : typesZ) printf("     %s\n", s.c_str());
    vector<u8> G(N5), H(N5); for (ll k = 0; k < N5; k++) { ll q = refl(k); G[k] = NX[k] && NX[q]; H[k] = ALL[k] && ALL[q]; }
    ll g0 = count(G); ll g1 = close_(G); printf(" both ends without X-form: signatures %lld, after the exchanges %lld\n", g0, g1); show(G, 12);
    ll h0 = count(H); ll h1 = close_(H); printf(" both ends, X-forms allowed (control): signatures %lld, after the exchanges %lld\n", h0, h1); show(H, 6); }
