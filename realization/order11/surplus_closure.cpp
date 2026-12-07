// Exhaustive finite-field test of the surplus theorem (NOTES.md, Theorem 2), written from the definitions only.
// usage: ./surplus_closure P eps m k [part nparts]
//   eps=1: data with (m+1) A z = D z;  eps=0: data without this relation.  Model: A x^i = x^{i+1}/(m+i+1), D x^i = x^{i+1}.
// Question: is there a reachable datum over F_P, separated through degree k, with the minimal dimensions dim F_j = j-eps, j <= k?
// Method: if so, F_k restricts isomorphically to coordinates eps+1..k (Lemma 2 of NOTES; asserted below), so S_k is known from the first k coordinates, and every
// further coordinate is a functional psi on S_k with psi(D s) = x psi(s) and psi(A s) in span(previous) on S_{k-1}.  Adding all admissible functionals
// until nothing new appears gives the largest possible rank; separation needs rank dim S_k = k+1+k-eps.
// Two closures: "all" (every node x) and "no0" (no further coordinate with node 0; excludes the exceptional rows with lambda A = lambda D = 0).
// Prefixes containing an exceptional row (eps=0) are skipped and counted.  Normalization: z_1 = 1, z_i in {0,1}.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <cassert>
using namespace std;
typedef vector<int> V; typedef vector<V> Mt;
int P, eps, m, K; int inv_[64];
static int rref(Mt &M, int nc) { int r = 0; for (int c = 0; c < nc && r < (int)M.size(); c++) { int p = -1; for (int i = r; i < (int)M.size(); i++) if (M[i][c]) { p = i; break; }
    if (p < 0) continue; swap(M[p], M[r]); int iv = inv_[M[r][c]]; for (int &x : M[r]) x = x*iv%P;
    for (int i = 0; i < (int)M.size(); i++) if (i != r && M[i][c]) { int f = P-M[i][c]; for (int j = 0; j < (int)M[i].size(); j++) M[i][j] = (M[i][j]+f*M[r][j])%P; } r++; }
  M.resize(r); return r; }
static Mt nullsp(Mt M, int nc) { rref(M, nc); vector<int> pc; vector<char> is(nc, 0); for (auto &r : M) { int c = 0; while (!r[c]) c++; pc.push_back(c); is[c] = 1; }
  Mt N; for (int f = 0; f < nc; f++) if (!is[f]) { V v(nc, 0); v[f] = 1; for (int i = 0; i < (int)M.size(); i++) v[pc[i]] = (P-M[i][f])%P; N.push_back(v); } return N; }
int A[8][8], D[8], Z[8];
// pairs (v | poly coefficients 0..K)
static V opA(const V &s, int r) { V t(r+K+1, 0); for (int i = 0; i < r; i++) { int q = 0; for (int j = 0; j < i; j++) q += A[i][j]*s[j]; t[i] = q%P; }
  for (int i = 0; i < K; i++) t[r+i+1] = s[r+i]*inv_[(m+i+1)%P]%P; return t; }
static V opD(const V &s, int r) { V t(r+K+1, 0); for (int i = 0; i < r; i++) t[i] = D[i]*s[i]%P; for (int i = 0; i < K; i++) t[r+i+1] = s[r+i]; return t; }
static void spaces(int r, vector<Mt> &S) { S.clear(); V s(r+K+1, 0); for (int i = 0; i < r; i++) s[i] = Z[i]; s[r] = 1; S.push_back({s});
  for (int k = 0; k < K; k++) { Mt N = S.back(); Mt old = N; for (auto &x : old) { N.push_back(opA(x, r)); N.push_back(opD(x, r)); } rref(N, r+K+1); S.push_back(N); } }
static int dimF(const Mt &S, int r) { Mt F; for (auto &s : S) { V v(r); for (int i = 0; i < r; i++) { int q = 0, pw = 1; for (int j = 0; j <= K; j++) { q = (q+s[r+j]*pw)%P; pw = pw*D[i]%P; } v[i] = ((s[i]-q*Z[i])%P+P)%P; } F.push_back(v); } return rref(F, r); }
static bool reach(int r) { Mt M{V(Z, Z+r)}; int d = 1; while (1) { Mt N = M; for (auto &x : M) { V a(r), b(r); for (int i = 0; i < r; i++) { int q = 0; for (int j = 0; j < i; j++) q += A[i][j]*x[j]; a[i] = q%P; b[i] = D[i]*x[i]%P; } N.push_back(a); N.push_back(b); }
    int e = rref(N, r); if (e == d) return d == r; d = e; M = N; } }
static bool exceptional(int r) { Mt E; for (int j = 0; j < r; j++) { V v(r, 0); for (int i = j+1; i < r; i++) v[i] = A[i][j]; E.push_back(v); V w(r, 0); w[j] = D[j]; E.push_back(w); } return rref(E, r) < r; }
long npre = 0, nexc = 0, part, nparts, cnt3 = 0; map<int,long> hall, hno0;
static int closure(const vector<Mt> &S, bool no0) {
  int r = K; const Mt &Sk = S[K], &Sm = S[K-1]; int n = Sk.size(), nm = Sm.size(), w = r+K+1;
  // coordinates of vectors of S_k in its reduced basis = entries at the pivot columns
  vector<int> pc; for (auto &b : Sk) { int c = 0; while (!b[c]) c++; pc.push_back(c); }
  auto co = [&](const V &s) { V q(n); for (int i = 0; i < n; i++) q[i] = s[pc[i]]; return q; };
  Mt I, DA, DD; for (auto &s : Sm) { I.push_back(co(s)); DA.push_back(co(opA(s, r))); DD.push_back(co(opD(s, r))); } (void)w;
  Mt R; for (int i = 0; i < r; i++) { V f(n); for (int j = 0; j < n; j++) f[j] = Sk[j][i]; R.push_back(f); } rref(R, n);
  while (1) { // unknown psi (n), then coefficients a (|R|): psi.DA[s] - sum a_q R_q.I[s] = 0, psi.(DD[s]-x I[s]) = 0
    Mt T = R; int q = R.size(); for (int x = no0 ? 1 : 0; x < P; x++) { Mt E; for (int s = 0; s < nm; s++) { V e(n+q, 0), f(n+q, 0);
        for (int j = 0; j < n; j++) { e[j] = DA[s][j]; f[j] = ((DD[s][j]-x*I[s][j])%P+P)%P; }
        for (int l = 0; l < q; l++) { int t = 0; for (int j = 0; j < n; j++) t += R[l][j]*I[s][j]; e[n+l] = (P-t%P)%P; } E.push_back(e); E.push_back(f); }
      for (auto &v : nullsp(E, n+q)) T.push_back(V(v.begin(), v.begin()+n)); }
    int e = rref(T, n); if (e == q) return q; R = T; } }
static void rec(int r) { // r coordinates are set
  if (r >= 1) { if (!reach(r)) return; vector<Mt> S; spaces(r, S);
    if (r >= 2) for (int j = 1; j <= K; j++) if (dimF(S[j], r) > j-eps) return;
    if (!eps && exceptional(r)) { nexc++; return; }
    assert(dimF(S[r < K ? r : K], r) == (r < K ? r : K)-eps);          // Lemma 2
    if (r == 3 && (cnt3++ % nparts) != part) return;
    if (r == K) { npre++; assert((int)S[K].size() == 2*K+1-eps); hall[closure(S, false)]++; hno0[closure(S, true)]++; return; } }
  long tot = P; for (int j = 0; j < r; j++) tot *= P;
  for (Z[r] = (r == 0); Z[r] < 2; Z[r]++) for (long t = 0; t < tot; t++) { long u = t; D[r] = u%P; u /= P; for (int j = 0; j < r; j++) { A[r][j] = u%P; u /= P; } for (int j = r; j < 8; j++) A[r][j] = 0;
      if (eps) { int q = 0; for (int j = 0; j < r; j++) q += A[r][j]*Z[j]; if ((m+1)*q%P != D[r]*Z[r]%P) continue; }
      if (r == 1 && eps && false) continue; rec(r+1); } }
int main(int c, char **v) { P = atoi(v[1]); eps = atoi(v[2]); m = atoi(v[3]); K = atoi(v[4]); part = c > 5 ? atoi(v[5]) : 0; nparts = c > 5 ? atoi(v[6]) : 1; assert(P > m+K && P < 64 && K < 8);
  for (int i = 1; i < P; i++) for (int j = 1; j < P; j++) if (i*j%P == 1) inv_[i] = j;
  rec(0); printf("P=%d eps=%d m=%d k=%d part %ld/%ld: prefixes %ld (skipped with exceptional row: %ld); separation needs rank %d\n", P, eps, m, K, part, nparts, npre, nexc, 2*K+1-eps);
  printf("  closure rank histogram, all nodes:"); for (auto &h : hall) printf(" %d:%ld", h.first, h.second); printf("\n  no further node 0:"); for (auto &h : hno0) printf(" %d:%ld", h.first, h.second); puts(""); }
