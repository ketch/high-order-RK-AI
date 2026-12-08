// Exhaustive search in the abstract stage model, modulo P.  (Lemmas 2 and 3.)
// Coordinates of a row of Z = R_k(s): its entries at the last stages of Z.  So Z = K^i and C = diag(c).
// W = R_(k+1): rows w with images wA in Z.   W2 = R_(k+2): rows with wA, wC in W and wCA = wAC+wAA.
// Types: a = alpha (unit vector, not in W), b = beta (in W, not W2), r = rho (in W2).
// new row ending at a stage with node c: r = (r_j, 1), r(C-c) = S is 0 at c-nodes, rA = a.  A is injective on W.
// Symmetries used: C -> C+const, (A,C) -> const(A,C), diagonal scaling of the coordinates, c-node coordinates
// changed by later c-node coordinates (so r_j = 0 at earlier c-nodes), r -> r+W (beta), r+W2 (rho).
// 'M' in TYPES (last letter): the last beta h is not enumerated freely.  If dim Z = 11 is reached, CHECK.md (Lemma 3,
//   "which last beta can occur") shows that after scaling there are F in W2, y != c_M, l' = FA in W(M-1) with
//   h = F(C-y), hA = l'(C-y+A), hC = c_M h + S, S = (y-c_M)(-l'+(mu-la)hA+s20 A+l0(y-C-A)), la = 1/(y-c_M), s20, l0 in W(M-1), s20 = 0 at y-nodes.
//   Then two rho whose images rA, r(C-c) are in W(M) must exist (dim ker A = 2 on W/W(M)); they are added first.
//   KEEP (argument 9, default 1): only a fraction KEEP of the states before M and of the choices of M is used, at random.
// usage: stages P TYPES MAXQ [DROP NSAMPLE SEED TIMELIMIT PRINT(0/1) KEEP]
//   TYPES, e.g. aabrb; then rho are added as long as possible, at most MAXQ.
//   DROP: 0 nothing; 1: A need not be injective (but (rA, r(C-c)) != 0 modulo W2);  2: entries at c-nodes not imposed;
//         3: without wCA = wAC+wAA
//   NSAMPLE > 0: at the LAST b of TYPES only NSAMPLE random choices per state instead of all.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <random>
#include <chrono>
using namespace std;
typedef long long ll;
const int N = 16;
int P, inv_[64], maxq, DROP = 0; ll nsample = 0; string types; mt19937_64 rng(1);
double tlimit = 1e18; chrono::steady_clock::time_point t0; bool timeout_ = false; bool Mmode = false; double keep = 1; int nwM = 0;
struct Row { int v[N], a[N], C[N]; bool two; };  // entries, rA, rC
struct St { int n; int c[N]; int nw; Row w[N]; int comp[N]; int nd; /* number of distinct nodes */ int anynz; string ty; };
ll reached[40]; ll states_base = 0; St best; int bestn = 0;

int echelon(vector<vector<int>>& M, int ncol, vector<int>& piv) {
  int r = 0; piv.clear();
  for (int c = 0; c < ncol && r < (int)M.size(); c++) {
    int p = -1; for (int i = r; i < (int)M.size(); i++) if (M[i][c]) { p = i; break; }
    if (p < 0) continue;
    swap(M[p], M[r]); int iv = inv_[M[r][c]];
    for (auto& x : M[r]) x = x * iv % P;
    for (int i = 0; i < (int)M.size(); i++) if (i != r && M[i][c]) { int f = P - M[i][c]; for (int j = 0; j < (int)M[i].size(); j++) if (M[r][j]) M[i][j] = (M[i][j] + f * M[r][j]) % P; }
    piv.push_back(c); r++;
  }
  return r;
}
vector<vector<int>> nullspace(vector<vector<int>> M, int ncol) {
  vector<int> piv; int r = echelon(M, ncol, piv); vector<char> isp(ncol, 0); for (int p : piv) isp[p] = 1;
  vector<vector<int>> K;
  for (int f = 0; f < ncol; f++) if (!isp[f]) { vector<int> x(ncol, 0); x[f] = 1; for (int i = 0; i < r; i++) x[piv[i]] = (P - M[i][f]) % P; K.push_back(x); }
  return K;
}
bool injective(const St& s) {
  vector<vector<int>> M; for (int i = 0; i < s.nw; i++) M.emplace_back(s.w[i].a, s.w[i].a + s.n);
  vector<int> piv; return echelon(M, s.n, piv) == s.nw;
}
bool nodeok(const St& s, int c) { // canonical nodes under affine maps: 0, then 1, then anything
  if (s.nd == 0) return c == 0;
  if (s.nd == 1) return c <= 1;
  return true;
}
void setnode(St& s, int c) { bool old = false; for (int i = 0; i < s.n; i++) if (s.c[i] == c) old = true; if (!old && s.nd < 2) s.nd++; s.c[s.n] = c; }
void merge(St& t, const Row& r) { int nc = t.n - 1; for (int j = 0; j < nc; j++) if (r.v[j] || r.a[j]) { int x = t.comp[j]; if (x != nc) for (int l = 0; l <= nc; l++) if (t.comp[l] == x) t.comp[l] = nc; } }
void step(const St& s, int pos, int q);
void out(const St& s) {
  printf("example, %d rows, types %s, nodes", s.n, s.ty.c_str()); for (int i = 0; i < s.n; i++) printf(" %d", s.c[i]); printf("\n");
  for (int i = 0; i < s.nw; i++) { printf("  %s row", s.w[i].two ? "rho " : "beta"); for (int j = 0; j < s.n; j++) printf(" %d", s.w[i].v[j]); printf("  A:"); for (int j = 0; j < s.n; j++) printf(" %d", s.w[i].a[j]); printf("\n"); }
}
void record(const St& s) { reached[s.n]++; if (s.n > bestn) { bestn = s.n; best = s; } }

void fixC(St& t, const int* S) { // C image of the newest row; with DROP 2 the row is a unit vector and rC = c r+S
  Row& r = t.w[t.nw - 1]; int n = t.n - 1, c = t.c[n];
  if (DROP != 2) { for (int j = 0; j <= n; j++) r.C[j] = r.v[j] * t.c[j] % P; return; }
  for (int j = 0; j < n; j++) { r.v[j] = 0; r.C[j] = S[j]; } r.C[n] = c;
}
void addalpha(const St& s, int pos) {
  for (int c = 0; c < P; c++) if (nodeok(s, c)) { St t = s; setnode(t, c); t.comp[t.n] = t.n; t.n++; t.ty += 'a'; step(t, pos + 1, 0); }
}
void addbeta(const St& s, int pos, bool last) {
  // complement of WA in Z, by echelon form (coordinate positions not pivots)
  vector<vector<int>> M; for (int i = 0; i < s.nw; i++) M.emplace_back(s.w[i].a, s.w[i].a + s.n);
  vector<int> piv; int rk = echelon(M, s.n, piv); (void)rk; vector<char> isp(s.n, 0); for (int p : piv) isp[p] = 1;
  vector<int> fr; for (int j = 0; j < s.n; j++) if (!isp[j]) fr.push_back(j);
  for (int c = 0; c < P; c++) if (nodeok(s, c)) {
    vector<int> slots; // coordinates of S that are free
    for (int j = 0; j < s.n; j++) if (s.c[j] != c || DROP == 2) slots.push_back(j);
    int na = fr.size(), ns = slots.size(); ll tot = 1; for (int i = 0; i < na + ns; i++) tot *= P;
    bool samp = last && nsample > 0 && nsample < tot; ll cnt = samp ? nsample : tot;
    for (ll it = 0; it < cnt; it++) {
      ll x = samp ? (ll)(rng() % tot) : it;
      if (timeout_) return;
      St t = s; Row& r = t.w[t.nw]; memset(&r, 0, sizeof r); bool anya = false; bool ok = true;
      for (int i = 0; i < na; i++) { r.a[fr[i]] = x % P; if (x % P) anya = true; x /= P; }
      int SS[N] = {0};
      if (!anya) continue;                                // A injective on W
      for (int i = 0; i < ns; i++) { int S = x % P; x /= P; int j = slots[i]; SS[j] = S; if (DROP == 2) r.v[j] = S; else r.v[j] = S * inv_[(s.c[j] - c + P) % P] % P; }
      if (!ok) continue;
      // scaling: in each component the first nonzero entry of (a, v) is 1
      { char seen[N] = {0}; for (int pass = 0; pass < 2 && ok; pass++) for (int j = 0; j < s.n; j++) { int y = pass ? r.v[j] : r.a[j]; if (y && !seen[s.comp[j]]) { seen[s.comp[j]] = 1; if (y != 1) { ok = false; break; } } } }
      if (!ok) continue;
      r.v[s.n] = 1; r.two = false; t.nw++; setnode(t, c); t.comp[t.n] = t.n; t.n++; merge(t, r); fixC(t, SS); t.ty += 'b';
      step(t, pos + 1, 0);
    }
  }
}
bool addrho(const St& s, int pos, int q) { // returns whether some rho exists
  bool any = false; int n = s.n, nall = s.nw, nw = s.nw, c0 = 0;
  bool first2 = Mmode && pos >= (int)types.size() && q <= 2 && q >= 1;        // the two rows of the kernel first, nodes in increasing order
  if (first2) { nw = nwM; if (q == 2) c0 = s.c[n - 1]; }
  for (int c = c0; c < P; c++) if (nodeok(s, c)) {
    // unknowns al (nw), sg (nw): a = sum al w, S = sum sg w
    vector<vector<int>> M;
    if (DROP != 3) for (int j = 0; j < n; j++) { vector<int> e(2 * nw); for (int i = 0; i < nw; i++) { e[i] = (s.w[i].C[j] + (P - c) * s.w[i].v[j] + s.w[i].a[j]) % P; e[nw + i] = (P - s.w[i].a[j]) % P; } M.push_back(e); }
    if (DROP != 2) for (int j = 0; j < n; j++) if (s.c[j] == c) { vector<int> e(2 * nw, 0); for (int i = 0; i < nw; i++) e[nw + i] = s.w[i].v[j]; M.push_back(e); }
    vector<vector<int>> K = nullspace(M, 2 * nw); if (K.empty()) continue;
    // as vectors (a,S) in Z+Z; remove the trivial ones from W2
    vector<vector<int>> B; 
    for (int i = 0; i < nall; i++) if (s.w[i].two) { vector<int> e(2 * n); for (int j = 0; j < n; j++) { e[j] = s.w[i].a[j]; e[n + j] = (s.w[i].C[j] + (P - c) * s.w[i].v[j]) % P; } B.push_back(e); }
    vector<int> piv; int r0 = B.empty() ? 0 : echelon(B, 2 * n, piv); B.resize(r0);
    vector<vector<int>> R;
    for (auto& k : K) { vector<int> e(2 * n, 0); for (int i = 0; i < nw; i++) for (int j = 0; j < n; j++) { e[j] += k[i] * s.w[i].v[j]; e[n + j] += k[nw + i] * s.w[i].v[j]; } for (auto& x : e) x %= P;
      for (int i = 0; i < r0; i++) if (e[piv[i]]) { int f = P - e[piv[i]]; for (int j = 0; j < 2 * n; j++) e[j] = (e[j] + f * B[i][j]) % P; } R.push_back(e); }
    vector<int> pv; int d = echelon(R, 2 * n, pv); if (!d) continue;
    // all lines of the d-dimensional quotient
    ll tot = 1; for (int i = 0; i < d; i++) tot *= P;
    for (ll x = 1; x < tot; x++) {
      ll y = x; vector<int> co(d); int lead = 0; for (int i = 0; i < d; i++) { co[i] = y % P; y /= P; if (!lead && co[i]) lead = co[i]; } if (lead != 1) continue;
      St t = s; Row& r = t.w[t.nw]; memset(&r, 0, sizeof r); bool ok = true; int SS[N] = {0};
      for (int j = 0; j < n; j++) { int a = 0, S = 0; for (int i = 0; i < d; i++) { a += co[i] * R[i][j]; S += co[i] * R[i][n + j]; } a %= P; S %= P; r.a[j] = a; SS[j] = S; if (DROP == 2) r.v[j] = S; else if (s.c[j] != c) r.v[j] = S * inv_[(s.c[j] - c + P) % P] % P; else if (S) ok = false; }
      if (!ok) { fprintf(stderr, "internal error\n"); exit(1); }
      r.v[n] = 1; r.two = true; t.nw++; setnode(t, c); t.comp[t.n] = t.n; t.n++; merge(t, r); fixC(t, SS); t.ty += 'r';
      if (DROP != 1 && !injective(t)) continue;
      any = true; if (timeout_) return true;
      step(t, pos, q);
    }
  }
  return any;
}
void addM(const St& s, int pos) {
  int n = s.n, nw = s.nw; nwM = nw + 1;
  auto skip = [&]() { return keep < 1 && (rng() >> 11) * 0x1.0p-53 >= keep; };
  if (skip()) return;
  // lines in W/(W2 A): representatives l'
  vector<vector<int>> T; for (int i = 0; i < nw; i++) if (s.w[i].two) T.emplace_back(s.w[i].a, s.w[i].a + n);
  vector<int> pv; int r0 = T.empty() ? 0 : echelon(T, n, pv); T.resize(r0);
  vector<vector<int>> R;
  for (int i = 0; i < nw; i++) { vector<int> e(s.w[i].v, s.w[i].v + n); for (int k = 0; k < r0; k++) if (e[pv[k]]) { int f = P - e[pv[k]]; for (int j = 0; j < n; j++) e[j] = (e[j] + f * T[k][j]) % P; } R.push_back(e); }
  vector<int> p2; int d = echelon(R, n, p2); R.resize(d);
  ll tot = 1; for (int i = 0; i < d; i++) tot *= P;
  for (ll x = 1; x < tot; x++) {
    ll z = x; vector<int> lp(n, 0); int lead = 0;
    for (int i = 0; i < d; i++) { int co = z % P; z /= P; if (!lead && co) lead = co; for (int j = 0; j < n; j++) lp[j] = (lp[j] + co * R[i][j]) % P; }
    if (lead != 1) continue;
    vector<int> rest(lp), lA(n, 0);   // l'A, from the coordinates of l' in the basis of W (last stages are different)
    for (int i = nw - 1; i >= 0; i--) { int la = n - 1; while (!s.w[i].v[la]) la--; int f = rest[la] * inv_[s.w[i].v[la]] % P; for (int j = 0; j < n; j++) { rest[j] = (rest[j] + (P - f) * s.w[i].v[j]) % P; lA[j] = (lA[j] + f * s.w[i].a[j]) % P; } }
    for (int j = 0; j < n; j++) if (rest[j]) { fprintf(stderr, "l' not in W\n"); exit(1); }
    for (int y = 0; y < P; y++) {
      vector<int> hA(n); for (int j = 0; j < n; j++) hA[j] = ((s.c[j] - y + P) * lp[j] + lA[j]) % P;
      { vector<vector<int>> M; for (int i = 0; i < nw; i++) M.emplace_back(s.w[i].a, s.w[i].a + n); M.push_back(hA); vector<int> q; if (echelon(M, n, q) != nw + 1) continue; }
      for (int c = 0; c < P; c++) if (c != y && nodeok(s, c)) {
        int k = (y - c + P) % P, la = inv_[k];
        auto cst = [&](int j) { return (2 * P - lp[j] + (P - la) * hA[j]) % P; };
        const int nv = 2 * nw + 2;   // unknowns mu, u_i (s20 = sum u_i w_i), 1, z_i (l0 = sum z_i w_i)
        auto L0 = [&](int i, int j) { return (y * s.w[i].v[j] + (P - 1) * (s.w[i].C[j] + s.w[i].a[j])) % P; };   // w_i(y-C-A)
        vector<vector<int>> M;
        for (int j = 0; j < n; j++) {
          if (s.c[j] == y || s.c[j] == c) { vector<int> e(nv); e[0] = hA[j]; for (int i = 0; i < nw; i++) { e[1 + i] = s.w[i].a[j]; e[nw + 2 + i] = L0(i, j); } e[nw + 1] = cst(j); M.push_back(e); }
          if (s.c[j] == y) { vector<int> e(nv, 0); for (int i = 0; i < nw; i++) e[1 + i] = s.w[i].v[j]; M.push_back(e); }
        }
        vector<vector<int>> K = nullspace(M, nv), D; vector<int> S0; vector<pair<int, vector<int>>> raw;
        for (auto& kk : K) {
          vector<int> e(n); for (int j = 0; j < n; j++) { int t = kk[0] * hA[j] + kk[nw + 1] * cst(j); for (int i = 0; i < nw; i++) t += kk[1 + i] * s.w[i].a[j] + kk[nw + 2 + i] * L0(i, j); e[j] = (t % P) * k % P; }
          if (kk[nw + 1]) { if (S0.empty() ) { int f = inv_[kk[nw + 1]]; S0 = e; for (auto& q : S0) q = q * f % P; } raw.push_back({kk[nw + 1], e}); } else D.push_back(e);
        }
        if (S0.empty()) continue;
        for (auto& pr : raw) { vector<int> e(n); for (int j = 0; j < n; j++) e[j] = (pr.second[j] + (P - pr.first) * S0[j]) % P; D.push_back(e); }
        vector<int> q; int dd = D.empty() ? 0 : echelon(D, n, q); ll t2 = 1; for (int i = 0; i < dd; i++) t2 *= P;
        for (ll xx = 0; xx < t2; xx++) {
          if (timeout_) return;
          if (skip()) continue;
          ll zz = xx; vector<int> S(S0); for (int i = 0; i < dd; i++) { int f = zz % P; zz /= P; for (int j = 0; j < n; j++) S[j] = (S[j] + f * D[i][j]) % P; }
          St t = s; Row& r = t.w[t.nw]; memset(&r, 0, sizeof r);
          for (int j = 0; j < n; j++) { r.a[j] = hA[j]; if (s.c[j] != c) r.v[j] = S[j] * inv_[(s.c[j] - c + P) % P] % P; }
          r.v[n] = 1; r.two = false; t.nw++; setnode(t, c); t.comp[t.n] = t.n; t.n++; merge(t, r); fixC(t, &S[0]); t.ty += 'b'; step(t, pos + 1, 0);
        }
      }
    }
  }
}
void step(const St& s, int pos, int q) {
  if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() > tlimit) { timeout_ = true; return; }
  if (pos < (int)types.size()) {
    if (types[pos] == 'a') addalpha(s, pos);
    else if (types[pos] == 'b') addbeta(s, pos, types.find('b', pos + 1) == string::npos);
    else if (types[pos] == 'M') addM(s, pos);
    else addrho(s, pos + 1, 0);
    return;
  }
  if (q == 0) states_base++;
  record(s);
  if (q < maxq) addrho(s, pos, q + 1);
}
int main(int argc, char** argv) {
  P = atoi(argv[1]); types = argv[2]; maxq = atoi(argv[3]); if (argc > 4) DROP = atoi(argv[4]); if (argc > 5) nsample = atoll(argv[5]); if (argc > 6) rng.seed(atoi(argv[6])); if (argc > 7) tlimit = atof(argv[7]);
  Mmode = types.back() == 'M'; if (argc > 9) keep = atof(argv[9]);
  for (int i = 1; i < P; i++) for (int j = 1; j < P; j++) if (i * j % P == 1) inv_[i] = j;
  t0 = chrono::steady_clock::now();
  St s; s.n = s.nw = s.nd = 0; memset(s.comp, 0, sizeof s.comp); step(s, 0, 0);
  printf("P %d types %s maxq %d drop %d sample %lld keep %g%s: base states %lld; rows reached:", P, types.c_str(), maxq, DROP, nsample, keep, timeout_ ? " TIME LIMIT" : "", states_base);
  for (int i = 0; i < 40; i++) if (reached[i]) printf(" %d:%lld", i, reached[i]);
  printf("  (%.1f s)\n", chrono::duration<double>(chrono::steady_clock::now() - t0).count());
  if (argc > 8 && atoi(argv[8])) out(best);
}
