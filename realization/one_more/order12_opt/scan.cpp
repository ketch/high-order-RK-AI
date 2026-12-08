// For one middle solution: all zeros (r3, h6) of the two nonlinear equations on a random sample of (c11, r2), with the size of the method and the error norm.
// usage: scan MIDFILE LINE SEED SECONDS OUT [c11min c11max]     output: C13 max|a| sum|b| cmin cmax c11 r2 c2/a r3 h6 e12
#include "family.hpp"
#include <chrono>
#include <random>
int main(int ac, char **av) { typedef ld T; FILE *f = fopen(av[1], "r"); int line = atoi(av[2]); quad z[5]; double hi, lo; for (int l = 0; l <= line; l++) for (quad &v : z) { if (fscanf(f, "%lf %lf", &hi, &lo) != 2) return 1; v = (quad)hi+(quad)lo; } fclose(f);
  Trees tr(13); std::mt19937_64 g(atoi(av[3])); double tmax = atof(av[4]); std::uniform_real_distribution<double> U(0, 1); auto t0 = std::chrono::steady_clock::now(); auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
  FILE *fo = fopen(av[5], "wx"); if (!fo) { puts("output file exists"); return 1; } double lo11 = ac > 6 ? atof(av[6]) : 0, hi11 = ac > 7 ? atof(av[7]) : 1;
  auto m0 = middle<quad>(z[0], z[1], z[2], z[3], z[4]); long n = 0, starts = 0, conv = 0, good = 0, bad = 0; double best = 1e99;
  while (el() < tmax) { n++; quad c11 = lo11+(hi11-lo11)*U(g), r2 = -0.5+2*U(g); if (n%4 == 0) r2 = -2+5*U(g); auto mq = m0; with_x11(mq, c11);
    Mid<T> m; m.a = mq.a; m.x6 = mq.x6; m.x8 = mq.x8; m.x9 = mq.x9; m.x10 = mq.x10; m.t7 = mq.t7; m.t8 = mq.t8; for (int i = 0; i < 7; i++) { m.nu9.m[i] = mq.nu9.m[i]; m.nu10.m[i] = mq.nu10.m[i]; } m.f5 = P<T>(mq.f5.n); for (int i = 0; i < 12; i++) m.f5.a[i] = mq.f5.a[i];
    m.d = mq.d; m.ka = mq.ka; m.h8 = mq.h8; m.rho = mq.rho; m.sig = mq.sig; LeftH<T> L{Half<T>(false, T(1), T(2), T(3)), {}, 0, {}}; try { L = left_half<T>(m, m.a/3, T(c11)); } catch (Fail &) { continue; }
    std::vector<std::array<double, 2>> Z; auto G = [&](T *x, T *r) { auto R = right_half<T>(m, T(r2), x[0], x[1]); auto S = join(L, R); auto q = nonlinear(L, S); r[0] = q.F[0]; r[1] = q.F[1]; };
    for (int s = 0; s < 60; s++) { starts++; T x[2] = {T(-0.7+2.4*U(g)), T(-0.5+2*U(g))}; try { if (!newton<T, 2>(G, x, 1e-9L, 1e-11L, 40, 0.3L)) continue;
        conv++; bool kn = false; for (auto &q : Z) kn |= std::fabs(q[0]-(double)x[0])+std::fabs(q[1]-(double)x[1]) < 1e-7; if (kn) continue; Z.push_back({(double)x[0], (double)x[1]});
        auto R = right_half<T>(m, T(r2), x[0], x[1]); auto S = join(L, R); auto q = nonlinear(L, S); auto M = tableau(L, R, S, q.th); double ma = 0, sb = 0, cm = 9, cM = -9; for (auto &r : M.A) for (T v : r) ma = std::max(ma, (double)ab(v)); for (T v : M.b) sb += ab((double)v); for (T v : M.c) { cm = std::min(cm, (double)v); cM = std::max(cM, (double)v); }
        if (!(ma < 3000)) { bad++; continue; } Method<double> D; for (int i = 0; i < 19; i++) { D.b[i] = M.b[i]; for (int j = 0; j < 19; j++) D.A[i][j] = M.A[i][j]; } double e, C; tr.eval(D, 13, e, C); if (!(e < 1e-5)) { bad++; continue; } good++;
        fprintf(fo, "%.6e %.5g %.5g %.5f %.5f %.17g %.17g %.17g %.17g %.17g %.1e\n", C, ma, sb, cm, cM, (double)c11, (double)r2, 1./3, (double)x[0], (double)x[1], e); fflush(fo);
        double ob = C*(1+ma/1000); if (ob < best) { best = ob; printf("C13 %.4e max|a| %.4g sum|b| %.4g c in [%.4f, %.4f]  c11 %.5f r2 %.5f r3 %.6f h6 %.6f e12 %.0e  t=%.0f\n", C, ma, sb, cm, cM, (double)c11, (double)r2, (double)x[0], (double)x[1], e, el()); fflush(stdout); } } catch (Fail &) { } } }
  printf("samples %ld starts %ld converged %ld; methods %ld, rejected %ld\n", n, starts, conv, good, bad); }
