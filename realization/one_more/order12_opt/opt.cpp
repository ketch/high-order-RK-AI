// Local optimization in the three free parameters (c11, r2, c2/a) with continuation of the zero (r3, h6).
// usage: opt MIDFILE LINE SCANFILE NBEST AMAX BMAX CLO CHI SECONDS OUT
// Objective: log10 C13 + 4 max(0, log10(max|a|/AMAX)) + 4 max(0, log10(sum|b|/BMAX)) + 40 (distance of the nodes from [CLO, CHI]).  Nelder-Mead, restarted.
// SCANFILE: output of scan.cpp or of this program; the NBEST lines with the smallest objective (in different places) are the starts.
#include "family.hpp"
#include <chrono>
#include <random>
typedef ld T; Trees *tr; Mid<quad> m0; double AMAX, BMAX, CLO, CHI; long nev = 0;
struct Pt { double p[3], z[2], C, ma, sb, cm, cM, e, ob; };
double objective(const Pt &q) { double o = std::log10(q.C)+4*std::max(0., std::log10(q.ma/AMAX))+4*std::max(0., std::log10(q.sb/BMAX))+40*(std::max(0., CLO-q.cm)+std::max(0., q.cM-CHI)); return o; }
bool evalp(Pt &q) { nev++; q.ob = 1e9; auto mq = m0; with_x11(mq, (quad)q.p[0]); Mid<T> m; m.a = mq.a; m.x6 = mq.x6; m.x8 = mq.x8; m.x9 = mq.x9; m.x10 = mq.x10; m.t7 = mq.t7; m.t8 = mq.t8; for (int i = 0; i < 7; i++) { m.nu9.m[i] = mq.nu9.m[i]; m.nu10.m[i] = mq.nu10.m[i]; } m.f5 = P<T>(mq.f5.n); for (int i = 0; i < 12; i++) m.f5.a[i] = mq.f5.a[i];
  m.d = mq.d; m.ka = mq.ka; m.h8 = mq.h8; m.rho = mq.rho; m.sig = mq.sig;
  try { auto L = left_half<T>(m, m.a*(T)q.p[2], (T)q.p[0]); auto G = [&](T *x, T *r) { auto R = right_half<T>(m, (T)q.p[1], x[0], x[1]); auto S = join(L, R); auto n = nonlinear(L, S); r[0] = n.F[0]; r[1] = n.F[1]; };
    T x[2] = {q.z[0], q.z[1]}; if (!newton<T, 2>(G, x, 1e-9L, 1e-12L, 25, 0.05L)) return false; q.z[0] = x[0]; q.z[1] = x[1];
    auto R = right_half<T>(m, (T)q.p[1], x[0], x[1]); auto S = join(L, R); auto n = nonlinear(L, S); auto M = tableau(L, R, S, n.th); q.ma = q.sb = 0; q.cm = 9; q.cM = -9; for (auto &r : M.A) for (T v : r) q.ma = std::max(q.ma, (double)ab(v)); for (T v : M.b) q.sb += (double)ab(v); for (T v : M.c) { q.cm = std::min(q.cm, (double)v); q.cM = std::max(q.cM, (double)v); }
    Method<double> D; for (int i = 0; i < 19; i++) { D.b[i] = M.b[i]; for (int j = 0; j < 19; j++) D.A[i][j] = M.A[i][j]; } tr->eval(D, 13, q.e, q.C); if (!(q.e < 1e-7)) return false; q.ob = objective(q); return std::isfinite(q.ob); } catch (Fail &) { return false; } }
int main(int ac, char **av) { FILE *f = fopen(av[1], "r"); int line = atoi(av[2]); quad z[5]; double hi, lo; for (int l = 0; l <= line; l++) for (quad &v : z) { if (fscanf(f, "%lf %lf", &hi, &lo) != 2) return 1; v = (quad)hi+(quad)lo; } fclose(f);
  m0 = middle<quad>(z[0], z[1], z[2], z[3], z[4]); Trees t(13); tr = &t; int nb = atoi(av[4]); AMAX = atof(av[5]); BMAX = atof(av[6]); CLO = atof(av[7]); CHI = atof(av[8]); double tmax = atof(av[9]);
  std::vector<Pt> S; f = fopen(av[3], "r"); Pt q; while (fscanf(f, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &q.C, &q.ma, &q.sb, &q.cm, &q.cM, &q.p[0], &q.p[1], &q.p[2], &q.z[0], &q.z[1], &q.e) == 11) { q.ob = objective(q); S.push_back(q); } fclose(f);
  std::sort(S.begin(), S.end(), [](const Pt &a, const Pt &b) { return a.ob < b.ob; }); std::vector<Pt> st; for (auto &s : S) { bool far = true; for (auto &u : st) { double d = 0; for (int k = 0; k < 2; k++) d += std::fabs(s.p[k]-u.p[k])+std::fabs(s.z[k]-u.z[k]); far &= d > 0.15; } if (far) st.push_back(s); if ((int)st.size() == nb) break; }
  FILE *fo = fopen(av[10], "wx"); if (!fo) { puts("output file exists"); return 1; } std::mt19937_64 g(1); std::normal_distribution<double> N; auto t0 = std::chrono::steady_clock::now(); auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
  for (size_t is = 0; is < st.size(); is++) { Pt best = st[is]; if (!evalp(best)) { printf("start %zu failed\n", is); continue; } double ob0 = best.ob; double tend = tmax*(is+1)/st.size(); double h = 0.03; int stall = 0;
    while (el() < tend && stall < 3) { double was = best.ob; Pt s[4]; s[0] = best; for (int i = 1; i < 4; i++) { s[i] = best; for (int k = 0; k < 3; k++) s[i].p[k] += h*N(g); s[i].z[0] = best.z[0]; if (!evalp(s[i])) { i--; h *= 0.9; if (h < 1e-9) break; } }
      for (int it = 0; it < 150 && el() < tend; it++) { std::sort(s, s+4, [](const Pt &a, const Pt &b) { return a.ob < b.ob; }); double sz = 0; for (int k = 0; k < 3; k++) sz += std::fabs(s[3].p[k]-s[0].p[k]); if (sz < 1e-8) break; double c[3]; for (int k = 0; k < 3; k++) c[k] = (s[0].p[k]+s[1].p[k]+s[2].p[k])/3;
        auto tryp = [&](double a) { Pt q = s[0]; for (int k = 0; k < 3; k++) q.p[k] = c[k]+a*(s[3].p[k]-c[k]); evalp(q); return q; }; Pt r = tryp(-1);
        if (r.ob < s[0].ob) { Pt e = tryp(-2); s[3] = e.ob < r.ob ? e : r; } else if (r.ob < s[2].ob) s[3] = r; else { Pt e = tryp(r.ob < s[3].ob ? -0.5 : 0.5); if (e.ob < std::min(r.ob, s[3].ob)) s[3] = e; else for (int i = 1; i < 4; i++) { Pt o = s[i]; for (int k = 0; k < 3; k++) o.p[k] = (s[0].p[k]+s[i].p[k])/2; o.z[0] = s[0].z[0]; o.z[1] = s[0].z[1]; evalp(o); s[i] = o; } } }
      for (auto &q : s) if (q.ob < best.ob) best = q; if (was-best.ob < 1e-4) stall++; else stall = 0; h = stall == 1 ? 0.1 : stall == 2 ? 0.003 : 0.03; }
    printf("start %2zu obj %.3f -> %.4f: C13 %.4e max|a| %.4g sum|b| %.4g c in [%.4f, %.4f] c11 %.6f r2 %.6f c2/a %.5f r3 %.6f h6 %.6f e12 %.0e (%ld ev, %.0f s)\n", is, ob0, best.ob, best.C, best.ma, best.sb, best.cm, best.cM, best.p[0], best.p[1], best.p[2], best.z[0], best.z[1], best.e, nev, el()); fflush(stdout);
    fprintf(fo, "%.6e %.5g %.5g %.5f %.5f %.17g %.17g %.17g %.17g %.17g %.1e\n", best.C, best.ma, best.sb, best.cm, best.cM, best.p[0], best.p[1], best.p[2], best.z[0], best.z[1], best.e); fflush(fo); } }
