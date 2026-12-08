// Random starts for the five middle equations in (a, x6, x8, x9, x10).   usage: middle_search SEED SECONDS OUT [LO HI]  (starts: 70% uniform in [LO,HI]^5, default [-0.6,1.6]; 30% three times as wide)
#include "family.hpp"
#include <chrono>
#include <random>
int main(int ac, char **av) { std::mt19937_64 g(atoi(av[1])); double tmax = atof(av[2]); std::uniform_real_distribution<double> U(ac > 4 ? atof(av[4]) : -0.6, ac > 5 ? atof(av[5]) : 1.6), U1(0, 1); auto t0 = std::chrono::steady_clock::now();
  auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }; std::vector<std::array<double, 5>> S, Deg; std::vector<int> cnt; long n = 0, conv = 0, ncl = 0; FILE *fo = fopen(av[3], "wx"); if (!fo) { puts("output file exists"); return 1; }
  while (el() < tmax) { n++; ld x[5]; bool wide = U1(g) < 0.3; for (ld &v : x) v = wide ? 3*(U(g)-0.5)+0.5 : U(g);
    auto f = [&](ld *x, ld *r) { auto m = middle<ld>(x[0], x[1], x[2], x[3], x[4]); for (int i = 0; i < 5; i++) r[i] = m.E[i]; };
    try { if (!newton<ld, 5>(f, x, 1e-9L, 1e-11L, 60, 0.3L)) continue; } catch (Fail &) { continue; }
    conv++; double y[5]; for (int i = 0; i < 5; i++) y[i] = x[i]; double md = 1e9, all[7] = {0, y[0]/2, y[0], y[1], y[2], y[3], y[4]}; for (int i = 0; i < 7; i++) for (int j = 0; j < i; j++) if (!(i == 1 && j >= 0) && j != 1) md = std::min(md, std::fabs(all[i]-all[j]));
    bool big = false; for (double v : y) big |= std::fabs(v) > 20; if (md < 1e-5 || std::fabs(y[0]) < 1e-5 || big) { ncl++; continue; }
    bool known = false; for (size_t i = 0; i < S.size(); i++) { double e = 0; for (int k = 0; k < 5; k++) e += std::fabs(S[i][k]-y[k]); if (e < 1e-6) { cnt[i]++; known = true; break; } } if (known) continue;
    quad z[5]; for (int i = 0; i < 5; i++) z[i] = x[i]; auto fq = [&](quad *x, quad *r) { auto m = middle<quad>(x[0], x[1], x[2], x[3], x[4]); for (int i = 0; i < 5; i++) r[i] = m.E[i]; };
    quad last = 1; bool ok = false; try { ok = newton<quad, 5>(fq, z, quad(1e-16), quad(1e-27), 12, quad(0.1), &last); } catch (Fail &) {} if (!ok) { ncl++; continue; } auto m = middle<quad>(z[0], z[1], z[2], z[3], z[4]);
    S.push_back({y[0], y[1], y[2], y[3], y[4]}); cnt.push_back(1); double er = 0; for (quad e : m.E) er = std::max(er, (double)ab(e)); with_x11(m, quad(0.37)); double ma = -1, mr[11] = {}; try { auto L = left_half(m, m.a/3, quad(0.37)); for (int i = 0; i < 11; i++) for (quad v : L.H.A[i]) mr[i] = std::max(mr[i], (double)ab(v)); ma = 0; for (int i = 0; i < 11; i++) ma = std::max(ma, mr[i]); } catch (Fail &e) {}
    printf("%3zu  a %.8f x6 %.8f x8 %.8f x9 %.8f x10 %.8f | d %.8f ka %.4g rho %.4g | resid %.0e min dist %.1e | max|a| left %.4g (rows 8..10: %.3g %.3g %.3g) t=%.0f\n", S.size(), y[0], y[1], y[2], y[3], y[4], (double)m.d, (double)m.ka, (double)m.rho, er, md, ma, mr[7], mr[8], mr[9], el()); fflush(stdout);
    for (quad v : z) { double hi = (double)v, lo = (double)(v-(quad)hi); fprintf(fo, "%.17g %.17g ", hi, lo); } fprintf(fo, "\n"); fflush(fo); }
  printf("starts %ld, converged %ld, rejected (equal nodes, large, or not regular) %ld, distinct %zu\ncounts:", n, conv, ncl, S.size()); for (int c : cnt) printf(" %d", c); puts(""); }
