// Can m = k-2 rows be followed by a down stage that leaves a plane U?  Exhaustive modulo P (nodes in F_P).  (Section 5.)
// V_j = <t,...,t^j>.  U in V_k: the plane killed by Z = R_k(s).  U' = U_(k+1)(s), dim 5, contains Q_1(U) (dim 4):
// U' = Q_1(U)+<v>, v unknown.  The coordinate (entry) of the rows at stage j is an element e_j of V_k/U with
//    (t-c_j)e_j in U',   J e_j in U' + span(e_i, i later than j).                                        (*)
// A system of stages exists iff the closure under (*) is all of V_k/U (adding entries never hurts).
// v is eliminated: first the closure L0 without v; then the first entry e that uses v gives
//    J e = be v+l, (t-c)e = al v, l in L0, so v comes from a linear system for each (al:be) and c.
// usage: plane P k MODE [A B]
//   every v is tried once (up to a factor); the search of a plane stops when a complete system is found.
//   MODE f: planes of the form (a) of growth9, Lemma 3: JU = <z1,z2>, t z1' = a z1-z2, (t-1) z2' = -g z1, g = n(n-a),
//           2 <= a < n <= k+1;  deg v = k+1 is imposed if n <= k (rows independent on V_k).
//           optional A B: only the planes number A, A+1, ..., B-1
//   A is injective on W iff the coefficient of t does not kill U' (otherwise rA = rC = 0 for this row): imposed,
//   except in MODE n (the same as f, without this condition; control).
//   MODE w: as f, but only entries that are independent on W = R_(k+1) are counted (stages that are not alpha, from the end).
//   MODE e: control, U killed by x1, I_0..I_(k-4)  (the rows of example8.py: k-2 rows)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <chrono>
using namespace std;
typedef vector<int> V; typedef vector<V> Mx; typedef long long ll;
int P, K; V inv_;
int md(ll x) { x %= P; return x < 0 ? x + P : x; }
int ech(Mx& M, int nc, V& piv) {
  int r = 0; piv.clear();
  for (int c = 0; c < nc && r < (int)M.size(); c++) {
    int p = r; while (p < (int)M.size() && !M[p][c]) p++; if (p == (int)M.size()) continue; swap(M[p], M[r]);
    int iv = inv_[M[r][c]]; for (auto& x : M[r]) x = x * iv % P;
    for (int i = 0; i < (int)M.size(); i++) if (i != r && M[i][c]) { int f = P - M[i][c]; for (size_t j = c; j < M[i].size(); j++) M[i][j] = (M[i][j] + f * M[r][j]) % P; }
    piv.push_back(c); r++;
  }
  return r;
}
Mx null_(Mx M, int nc) { V pv; int r = ech(M, nc, pv); V is(nc, 0); for (int p : pv) is[p] = 1; Mx K_; for (int f = 0; f < nc; f++) if (!is[f]) { V x(nc, 0); x[f] = 1; for (int i = 0; i < r; i++) x[pv[i]] = (P - M[i][f]) % P; K_.push_back(x); } return K_; }
V mulJ(const V& f) { V g(K + 2, 0); for (int i = 1; i <= K; i++) g[i + 1] = f[i] * inv_[(i + 1) % P] % P; return g; }    // index = exponent
V mulT(const V& f) { V g(K + 2, 0); for (int i = 1; i <= K; i++) g[i + 1] = f[i]; return g; }
struct Quot { Mx E; V pv; V fr; };                                                                  // space modulo a subspace
Quot quot(Mx B, int n) { Quot q; int r = ech(B, n, q.pv); B.resize(r); q.E = B; V is(n, 0); for (int p : q.pv) is[p] = 1; for (int j = 0; j < n; j++) if (!is[j]) q.fr.push_back(j); return q; }
V red(const Quot& q, V x) { for (size_t i = 0; i < q.E.size(); i++) if (x[q.pv[i]]) { int f = P - x[q.pv[i]]; for (size_t j = 0; j < x.size(); j++) x[j] = (x[j] + f * q.E[i][j]) % P; } V y; for (int j : q.fr) y.push_back(x[j]); return y; }

int dz, dq; Mx Jm, Tm, Im;   // images of the basis of V_k/U in V_(k+1)/Q_1(U): by J, t, inclusion (rows)
V one1;                      // coefficient of t, if Q_1(U) has order >= 2
V deg1;                      // coefficient functional of t^(k+1) on V_(k+1)/Q_1(U), if it is defined
bool setup(const Mx& U) {
  Mx Q; for (auto& u : U) { Q.push_back(u); Q.push_back(mulJ(u)); Q.push_back(mulT(u)); }
  Mx UU(U); for (auto& u : UU) { u.resize(K + 2); } Quot qu = quot(UU, K + 2), qq = quot(Q, K + 2);
  if (qq.E.size() != 4 || qu.E.size() != 2) return false;
  Jm.clear(); Tm.clear(); Im.clear();
  auto strip = [&](V y, const Quot& q) { V z; for (size_t i = 0; i < q.fr.size(); i++) if (q.fr[i] != 0) z.push_back(y[i]); return z; };
  for (int j : qu.fr) if (j >= 1 && j <= K) { V e(K + 2, 0); e[j] = 1; Jm.push_back(strip(red(qq, mulJ(e)), qq)); Tm.push_back(strip(red(qq, mulT(e)), qq)); Im.push_back(strip(red(qq, e), qq)); }
  dz = Jm.size(); dq = Jm[0].size(); deg1.assign(dq, 0); one1.assign(dq, 0);
  { bool low = true; for (auto& q : Q) if (q[1]) low = false; if (low) one1[0] = 1; else one1.clear(); }
  int idx = 0; bool top = false; for (int j : qq.fr) if (j) { if (j == K + 1) { deg1[idx] = 1; top = true; } idx++; }
  if (!top) deg1.clear();
  return true;
}
// closure for given v (empty: no v); L: basis in V_k/U coordinates
bool onW = false;             // MODE w: count only entries that are independent on W, i.e. in V_(k+1)/U' (no alpha)
int rankW(const Mx& L, const V& v) { Mx T; for (auto& l : L) { V y(dq, 0); for (int i = 0; i < dz; i++) if (l[i]) for (int j = 0; j < dq; j++) y[j] = (y[j] + l[i] * Im[i][j]) % P; T.push_back(y); } int e = 0; if (!v.empty()) { T.push_back(v); e = 1; } V pv; return ech(T, dq, pv) - e; }
int closure(const V& v, Mx& L) {
  bool grown = true;
  while (grown && (int)L.size() < dz) {
    grown = false;
    for (int c = 0; c < P && (int)L.size() < dz; c++) {
      int r = L.size(), nu = dz + (v.empty() ? 0 : 2) + r; Mx M;
      Mx LI; for (auto& l : L) { V y(dq, 0); for (int i = 0; i < dz; i++) if (l[i]) for (int j = 0; j < dq; j++) y[j] = (y[j] + l[i] * Im[i][j]) % P; LI.push_back(y); }
      for (int j = 0; j < dq; j++) {
        V a(nu, 0), b(nu, 0);
        for (int i = 0; i < dz; i++) { a[i] = md(Tm[i][j] - c * Im[i][j]); b[i] = Jm[i][j]; }
        for (int i = 0; i < r; i++) b[dz + i] = LI[i][j];
        if (!v.empty()) { a[dz + r] = v[j]; b[dz + r + 1] = v[j]; }
        M.push_back(a); M.push_back(b);
      }
      for (auto& x : null_(M, nu)) { V e(x.begin(), x.begin() + dz); Mx T(L); T.push_back(e); V pv; int rk = onW ? rankW(T, v) : ech(T, dz, pv); if (rk > (int)L.size()) { L.push_back(e); grown = true; } }
    }
  }
  return L.size();
}
map<int,ll> hist; set<V> seen; ll nv; int best; V bestv;
void tryv(V v, const Mx& L0) { if (best >= dz) return; for (int x : v) if (x) { int iv = inv_[x]; for (int& y : v) y = y * iv % P; break; } if (!seen.insert(v).second) return; nv++; Mx L; if (!onW) L = L0; int d = closure(v, L); hist[d]++; if (d > best) { best = d; bestv = v; } }
bool needinj = true;
void search(bool needdeg) { // all v
  hist.clear(); seen.clear(); nv = 0; best = 0; bestv.clear(); Mx L0; closure(V(), L0); best = L0.size(); int r = L0.size(); if (r == dz) return;
  Mx LI; for (auto& l : L0) { V y(dq, 0); for (int i = 0; i < dz; i++) for (int j = 0; j < dq; j++) y[j] = (y[j] + l[i] * Im[i][j]) % P; LI.push_back(y); }
  for (int c = 0; c < P; c++) for (int al = 0; al <= P; al++) { // al = P means be = 0, al = 1; else be = 1
    int nu = dz + r; Mx M;
    for (int j = 0; j < dq; j++) { V a(nu, 0);
      if (al < P) { for (int i = 0; i < dz; i++) a[i] = md(Tm[i][j] - c * Im[i][j] - al * Jm[i][j]); for (int i = 0; i < r; i++) a[dz + i] = md(al * LI[i][j]); }   // (t-c)e-al(Je-l) = 0
      else { for (int i = 0; i < dz; i++) a[i] = Jm[i][j]; for (int i = 0; i < r; i++) a[dz + i] = P - LI[i][j]; for (auto& x : a) x %= P; }                          // Je-l = 0
      M.push_back(a); }
    Mx N = null_(M, nu), W;
    for (auto& x : N) { V v(dq, 0); for (int j = 0; j < dq; j++) { ll s = 0; for (int i = 0; i < dz; i++) s += x[i] * (al < P ? Jm[i][j] : md(Tm[i][j] - c * Im[i][j])); if (al < P) for (int i = 0; i < r; i++) s -= x[dz + i] * LI[i][j]; v[j] = md(s); } W.push_back(v); }
    V pv; int d = ech(W, dq, pv); W.resize(d); if (!d) continue;
    ll tot = 1; for (int i = 0; i < d; i++) tot *= P; if (tot > 3000000) { printf("  too many v: c %d al %d dim %d\n", c, al, d); exit(1); }
    for (ll x = 1; x < tot; x++) { ll y = x; int lead = 0; V v(dq, 0); for (int i = 0; i < d; i++) { int q = y % P; y /= P; if (!lead) { lead = q; } for (int j = 0; j < dq; j++) v[j] = (v[j] + q * W[i][j]) % P; } if (lead != 1) continue;
      if (needdeg) { if (deg1.empty()) { printf("internal\n"); exit(1); } int s = 0; for (int j = 0; j < dq; j++) s += deg1[j] * v[j]; if (s % P == 0) continue; }
      if (needinj && !one1.empty() && !v[0]) continue;
      tryv(v, L0); }
  }
}
int main(int argc, char** argv) {
  P = atoi(argv[1]); K = atoi(argv[2]); char mode = argv[3][0]; int A = argc > 4 ? atoi(argv[4]) : 0, B = argc > 5 ? atoi(argv[5]) : 1 << 30;
  if (mode == 'n') needinj = false;
  if (mode == 'w') onW = true;
  if (P <= K + 1) { printf("P too small\n"); return 1; }
  inv_.assign(P, 0); for (int i = 1; i < P; i++) for (int j = 1; j < P; j++) if (i * j % P == 1) inv_[i] = j;
  if (mode == 'e') {
    Mx M; V x(K + 2, 0); x[1] = 1; M.push_back(x); V z(K + 2, 0); z[0] = 1; M.push_back(z); z[0] = 0; z[K + 1] = 1; M.push_back(z);
    for (int i = 0; i <= K - 4; i++) { V y(K + 2, 0); for (int n = 1; n <= K; n++) { ll q = 1; for (int h = 1; h <= i; h++) q = q * inv_[(n + h) % P] % P; y[n] = q; } M.push_back(y); } // needs n+i < P
    if (2 * K - 4 >= P) { printf("P too small\n"); return 1; }
    Mx U = null_(M, K + 2); if (!setup(U)) { printf("dim Q_1(U) is not 4\n"); return 1; }
    search(false); printf("k %d P %d example plane: rows %d, number of v %lld, largest closure %d, histogram", K, P, dz, nv, best); for (auto& h : hist) printf(" %d:%lld", h.first, h.second); printf("\n"); return 0;
  }
  int num = 0, over = 0; ll tv = 0; map<int,int> bh; auto t0 = chrono::steady_clock::now();
  for (int n = 3; n <= K + 1; n++) for (int a = 2; a < n; a++, num++) if (num >= A && num < B) {
    V z1(K + 2, 0), z2(K + 2, 0); int g = md(n * (n - a)); z1[a] = 1;
    for (int i = a; i <= n; i++) { if (i > a) z1[i] = md(-(ll)z2[i] * inv_[(i - a) % P]); if (i < n) z2[i + 1] = md((ll)(i * z2[i] + g * z1[i]) % P * inv_[i + 1]); else if (md(i * z2[i] + g * z1[i])) { printf("no plane?\n"); return 1; } }
    Mx U(2, V(K + 2, 0)); for (int i = 1; i <= n; i++) { U[0][i - 1] = z1[i] * i % P; U[1][i - 1] = z2[i] * i % P; }
    if (!setup(U)) { printf("k %d n %d a %d: dim Q_1(U) != 4 (monomials)\n", K, n, a); continue; }
    search(n <= K); tv += nv; over = max(over, best); bh[best]++;
    if (best >= dz) { printf("  COMPLETE: k %d, rows %d, n %d a %d; v", K, dz, n, a); for (int x : bestv) printf(" %d", x); printf("\n"); }
  }
  printf("k %d P %d form (a), %splanes [%d,%d): rows needed %d, v tried %lld, largest closure %d; planes by largest closure:", K, P, needinj ? "" : "A not injective, ", A, min(B, num), K - 2, tv, over); for (auto& h : bh) printf(" %d:%d", h.first, h.second);
  printf("  (%.1f s)\n", chrono::duration<double>(chrono::steady_clock::now() - t0).count());
}
