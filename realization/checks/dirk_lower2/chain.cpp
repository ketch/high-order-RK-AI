// chain.cpp: own exhaustive test of Lemma 6 of dirk/lower2/NOTES.md over F_P (P > K+3, so that th = -1, -2 are not among 2..K+1), without the case analysis of the notes.
// Rows r_1 (a-stage), r_2, r_3, ... in V_(k+1).  nu_(j+1)(r) = nu_j(rA), (j+1) nu_(j+1)(r) = nu_j(rD'), 1 <= j <= K, r = r_2, r_3, ...
// For given ka, la' (and th, for r_2) these are linear; all solutions are taken, modulo adding multiples of r_2, ..., r_(i-1).
// Imposed: the moments 1..K of the rows are independent (X_k = 0), (E), and (DR) with D = D' (type 0 = O) or D = D'-A (type 1 = N).
// Result: number of chains with i rows, and how many of them have no window of K-4 consecutive zeros in nu_1..nu_K(r_1).
// FAST=1: continue only the chains without a window (the window depends on r_1 only, so this loses no counterexample).
// usage: [FAST=1] ./chain P K type
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std; typedef vector<int> V; typedef vector<V> M;
bool fast = getenv("FAST") != 0; int P, K, ty, inv_[100]; long long n[9], bad[9]; int nu[9][40], al[9][9], be[9][9];
int md(long long x) { x %= P; return x < 0 ? x+P : x; }
V rref(M &a, int nc) { V piv; int r = 0; for (int c = 0; c < nc && r < (int)a.size(); c++) { int p = -1; for (int i = r; i < (int)a.size(); i++) if (a[i][c]) { p = i; break; } if (p < 0) continue; swap(a[p], a[r]); int iv = inv_[a[r][c]]; for (int k = c; k < nc; k++) a[r][k] = a[r][k]*iv%P;
    for (int i = 0; i < (int)a.size(); i++) if (i != r && a[i][c]) { int f = a[i][c]; for (int k = c; k < nc; k++) a[i][k] = md(a[i][k]-f*a[r][k]); } piv.push_back(c); r++; } a.resize(r); return piv; }
M nullsp(M a, int nc) { V piv = rref(a, nc); vector<char> isp(nc, 0); for (int c : piv) isp[c] = 1; M out; for (int c = 0; c < nc; c++) if (!isp[c]) { V v(nc, 0); v[c] = 1; for (int i = 0; i < (int)piv.size(); i++) v[piv[i]] = md(-a[i][c]); out.push_back(v); } return out; }
template<class F> void points(const M &R, int nc, F f) { int d = R.size(); for (int l = 0; l < d; l++) { long long tot = 1; for (int k = l+1; k < d; k++) tot *= P; for (long long c = 0; c < tot; c++) { V u = R[l]; long long x = c; for (int k = l+1; k < d; k++) { int g = x%P; x /= P; if (g) for (int a = 0; a < nc; a++) u[a] = (u[a]+g*R[k][a])%P; } f(u); } } }
bool indep(int m) { M a; for (int i = 1; i <= m; i++) a.push_back(V(nu[i]+1, nu[i]+K+1)); return (int)rref(a, K).size() == m; }
bool window() { int run = 0, b = 0; for (int j = 1; j <= K; j++) { run = nu[1][j] ? 0 : run+1; b = max(b, run); } return b >= K-4; }
void rec(int m) { n[m]++; if (!window()) { bad[m]++; if (m == 5 && bad[5] <= 3) { printf("  counterexample, nu(r_1):"); for (int j = 1; j <= K; j++) printf(" %d", nu[1][j]); puts(""); } } else if (fast) return; if (m == 5) return;
  int i = m+1, nc = 1+2*m;          // unknowns nu_1, al_1..al_m, be_1..be_m
  for (int ka = 0; ka < P; ka++) for (int la = 0; la < P; la++) {
    M f(K+2, V(nc, 0)); f[1][0] = 1; for (int j = 1; j <= K; j++) { for (int c = 0; c < nc; c++) f[j+1][c] = ka*f[j][c]%P; for (int l = 1; l <= m; l++) f[j+1][l] = (f[j+1][l]+nu[l][j])%P; }
    M eq; for (int j = 1; j <= K; j++) { V e(nc); for (int c = 0; c < nc; c++) e[c] = md((j+1)*f[j+1][c]-la*f[j][c]); for (int l = 1; l <= m; l++) e[m+l] = md(e[m+l]-nu[l][j]); eq.push_back(e); }
    if (m >= 2 && md(la-ty*ka) == md(be[m][m]-ty*al[m][m])) { V e(nc, 0); e[2*m] = 1; if (ty) e[m] = P-1; eq.push_back(e); }      // (DR)
    M S = nullsp(eq, nc); if (S.empty()) continue;
    M T; for (int l = 2; l <= m; l++) { V e(nc, 0); e[0] = nu[l][1]; for (int t = 1; t <= l; t++) { e[t] = md(al[l][t]-(t == l ? ka : 0)); e[m+t] = md(be[l][t]-(t == l ? la : 0)); } T.push_back(e); }
    V pT = rref(T, nc); M R; for (auto v : S) { for (size_t a = 0; a < pT.size(); a++) { int c = v[pT[a]]; if (c) for (int k = 0; k < nc; k++) v[k] = md(v[k]-c*T[a][k]); } R.push_back(v); } rref(R, nc);
    points(R, nc, [&](const V &u) {
      for (int l = 1; l <= m; l++) { al[i][l] = u[l]; be[i][l] = u[m+l]; } al[i][i] = ka; be[i][i] = la;
      for (int j = 1; j <= K+1; j++) { long long x = 0; for (int c = 0; c < nc; c++) x += f[j][c]*u[c]; nu[i][j] = md(x); }
      if (!indep(i)) return;
      M g; V z(nc, 0); for (auto &t : T) { V w(t.begin()+1, t.end()); g.push_back(w); } size_t r0 = rref(g, nc-1).size(); g.push_back(V(u.begin()+1, u.end())); if (rref(g, nc-1).size() == r0) return;   // (E) for r_i + multiples
      rec(i); }); } }
int main(int ac, char **av) { P = atoi(av[1]); K = atoi(av[2]); ty = atoi(av[3]); inv_[1] = 1; for (int a = 2; a < P; a++) for (int b = 1; b < P; b++) if (a*b%P == 1) inv_[a] = b;
  auto start = [&](int ka, int la, int a1, int th) { al[2][2] = ka; be[2][2] = la; al[2][1] = a1; be[2][1] = th; if (indep(2)) rec(2); };
  for (int ka = 0; ka < P; ka++) for (int la = 0; la < P; la++) {
    int xi; // scaling of t: the first nonzero one of ka, la is 1
    if (ka > 1 || (ka == 0 && la > 1)) continue; (void)xi;
    { nu[2][1] = 1; for (int j = 1; j <= K; j++) nu[2][j+1] = ka*nu[2][j]%P; for (int j = 1; j <= K; j++) nu[1][j] = md(((j+1)*ka-la)*(long long)nu[2][j]); start(ka, la, 0, 1); }       // al = 0
    for (int th = 0; th < P; th++) { M eq; for (int j = 1; j <= K; j++) { V e(K+1, 0); e[j] = md(j+1-th); e[j-1] = md(th*ka-la); eq.push_back(e); }
      points(nullsp(eq, K+1), K+1, [&](const V &u) { for (int j = 1; j <= K+1; j++) nu[2][j] = u[j-1]; for (int j = 1; j <= K; j++) nu[1][j] = md(nu[2][j+1]-ka*nu[2][j]); start(ka, la, 1, th); }); } }
  printf("P = %d, K = %d, type %c: chains with 2..5 rows:", P, K, ty ? 'N' : 'O'); for (int i = 2; i <= 5; i++) printf(" %lld", n[i]); printf("; without a window of dimension K-4:"); for (int i = 2; i <= 5; i++) printf(" %lld", bad[i]); puts(""); }
