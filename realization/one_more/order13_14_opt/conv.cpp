// Convergence test with constant steps in quadruple precision (33 digits).  usage: conv FILE...      compile: g++ -std=gnu++17 -O3 conv.cpp -lquadmath
// Problems: K  two-body problem, eccentricity 1/2, one period (exact solution: the initial value);
//           L  Lotka-Volterra u' = u(2-v), v' = v(u-1), (u,v)(0) = (1,3), t in [0,5];   P  pendulum-type system with time: x'' = -sin x + cos(t)/2, t in [0,10].
// For L and P the reference is the first FILE with 2600 steps (more than 3 times the number used below); a second reference from the last FILE gives its accuracy.
#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <functional>
// -DREAL=double: rounding errors in double precision, problem K only
#ifndef REAL
#define REAL __float128
#endif
typedef REAL Q; typedef std::vector<Q> V;
struct RK { std::string name; int s = 0; std::vector<V> A; V b, c; };
RK load(const char *f) { RK m; const char *p = strrchr(f, '/'); m.name = p ? p+1 : f; std::ifstream in(f); std::string l; std::vector<std::vector<std::string>> L; while (std::getline(in, l)) { std::istringstream ss(l); std::vector<std::string> w; std::string t; while (ss >> t) w.push_back(t); if (w.empty() || w[0][0] == '#') continue; L.push_back(w); if (w[0] == "b") m.s = std::max(m.s, atoi(w[1].c_str())); }
  m.A.assign(m.s, V(m.s, 0)); m.b.assign(m.s, 0); m.c.assign(m.s, 0); for (auto &w : L) { if (w[0] == "a") m.A[atoi(w[1].c_str())-1][atoi(w[2].c_str())-1] = strtoflt128(w[3].c_str(), 0); if (w[0] == "b") m.b[atoi(w[1].c_str())-1] = strtoflt128(w[2].c_str(), 0); } for (int i = 0; i < m.s; i++) for (int j = 0; j < i; j++) m.c[i] += m.A[i][j]; return m; }
typedef std::function<void(Q, const Q *, Q *)> F;
struct Prob { char id; int n; V y0; Q T; F f; };
V integrate(const RK &m, const Prob &p, long N) { int n = p.n, s = m.s; V y = p.y0, g(n); std::vector<V> k(s, V(n)); Q h = p.T/N; V comp(n, 0); for (long i = 0; i < N; i++) { Q t = h*i; for (int a = 0; a < s; a++) { for (int d = 0; d < n; d++) { Q u = 0; for (int j = 0; j < a; j++) if (m.A[a][j] != 0) u += m.A[a][j]*k[j][d]; g[d] = y[d]+h*u; } p.f(t+m.c[a]*h, g.data(), k[a].data()); }
    for (int d = 0; d < n; d++) { Q u = 0; for (int j = 0; j < s; j++) u += m.b[j]*k[j][d]; Q z = h*u-comp[d], w = y[d]+z; comp[d] = (w-y[d])-z; y[d] = w; } } return y; }
double dist(const V &a, const V &b) { Q s = 0; for (size_t i = 0; i < a.size(); i++) s += (a[i]-b[i])*(a[i]-b[i]); return (double)sqrtq(s); }
int main(int ac, char **av) { std::vector<RK> M; for (int i = 1; i < ac; i++) M.push_back(load(av[i])); std::vector<Prob> P;
  Q e = Q(0.5); P.push_back({'K', 4, {1-e, 0, 0, Q(sqrtq((1+e)/(1-e)))}, Q(2*M_PIq), [](Q, const Q *y, Q *f) { Q r2 = y[0]*y[0]+y[1]*y[1], r3 = r2*sqrtq(r2); f[0] = y[2]; f[1] = y[3]; f[2] = -y[0]/r3; f[3] = -y[1]/r3; }});
  P.push_back({'L', 2, {1, 3}, 5, [](Q, const Q *y, Q *f) { f[0] = y[0]*(2-y[1]); f[1] = y[1]*(y[0]-1); }});
  P.push_back({'P', 2, {1, 0}, 10, [](Q t, const Q *y, Q *f) { f[0] = y[1]; f[1] = -sinq(y[0])+cosq(t)/2; }});
  std::vector<long> E = {380, 570, 950, 1900, 3800, 7600, 15200};                                          // target numbers of function evaluations
  if (sizeof(Q) == 8) P.resize(1);
  for (auto &p : P) { V ref = p.y0; if (p.id != 'K') { ref = integrate(M[0], p, 2600); V r2 = integrate(M.back(), p, 2600); printf("problem %c: the two references differ by %.1e\n", p.id, dist(ref, r2)); }
    printf("problem %c: error at the end (Euclidean norm) | observed order between consecutive columns\n%-26s", p.id, "function evaluations ~"); for (long x : E) printf("%11ld", x); puts("");
    for (auto &m : M) { printf("%-26s", m.name.c_str()); std::vector<double> er, lh; for (long x : E) { long N = lround((double)x/m.s); er.push_back(dist(integrate(m, p, N), ref)); lh.push_back(std::log((double)N)); printf("%11.2e", er.back()); } printf("  |"); for (size_t i = 1; i < er.size(); i++) printf(" %5.2f", std::log(er[i-1]/er[i])/(lh[i]-lh[i-1])); puts(""); fflush(stdout); } } }
