// bud_count_g2.cpp (check B of pair_bound): copy of checks/block_count_b/bud_count.cpp, output restricted to g = GONLY (4th argument).
// bud_count.cpp (check B of block_count): copy of checks/constants_diag_b/own_count.cpp with the scenario budR added
// (a new rho stage at position > kappa + X in its exact block uses one unit of a level budget R; state field ex, <= 63).
// Usage: bud_count SCEN S  with SCEN = stored | blkhalf | budR | (other scenarios of own_count).
// Original header of own_count.cpp (check B of constants_diag): the event-model count N(g,h) of growth13/NOTES.md Section 2 (rules ALL),
// same semantics as ref_count.py (which is checked against growth13/count13.py), with these exact state reductions:
//   X = 1: alphas used / rows are not needed (0); betas used capped at 1 (only "some beta used" is tested); run0 capped at 2.
//   X = 0: kappa = alphas used; run0 is never tested (kappa >= 1 whenever a non-alpha event is possible), stored as 0;
//          betas used capped at 4 (tests: == 1, == 2, == 3); e = rows - alphas used capped at 10 (tests: > 2, > 4, > 5, > 9, == 1).
// Usage: own_count SCEN S   prints "g h N" for all g, h >= 1 with g + h <= S.
// SCEN: none, stored, thm11, H1, capk, cap0, capkF, cap0F  (caps as in ref_count.py SCEN); blkhalf = stored with exact blocks
// of at most kappa + 1 (X = 1), kappa (X = 0) new stages instead of L1 (not proved; the illustration of constants_diag 1.4)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;
static string scen;
static bool blk = false;
static int RB = -1;   // budget; -1 = no budget
static const int NOCAP = 1 << 29;
static int cap(int k, bool noBeta) {
    if (scen == "none") return NOCAP;
    if (scen == "stored" || scen == "blkhalf" || RB >= 0) { if (!noBeta) return NOCAP; if (k == 2) return 6; if (k == 3) return 12; return NOCAP; }
    if (k < 1) return NOCAP;
    if (scen == "thm11") return noBeta ? k * (k + 1) : NOCAP;
    if (scen == "H1") return noBeta ? 2 * k : NOCAP;
    if (scen == "capk") return noBeta ? k : NOCAP;
    if (scen == "cap0") return noBeta ? 0 : NOCAP;
    if (scen == "capkF") return k;
    if (scen == "cap0F") return 0;
    fprintf(stderr, "unknown scenario\n"); exit(2);
}
struct St { int X, kap, fa, fb, nb, run, run0, au, e, fx, ex; };
static inline St norm(St s) {
    if (s.X) { s.au = 0; s.e = 0; s.nb = min(s.nb, 1); s.run0 = min(s.run0, 2); }
    else { s.run0 = 0; s.nb = min(s.nb, 4); s.e = min(s.e, 10); }
    return s;
}
static inline uint64_t key(const St& s) {
    // fields: X 1 bit, fx 1, kap 8, fa 8, fb 8, nb 3, run 9, run0 2, au 8, e 4
    uint64_t k = s.X; k = k << 1 | s.fx; k = k << 8 | s.kap; k = k << 8 | s.fa; k = k << 8 | s.fb; k = k << 3 | s.nb;
    k = k << 9 | s.run; k = k << 2 | s.run0; k = k << 8 | s.au; k = k << 4 | s.e; k = k << 6 | s.ex; return k;
}
static unordered_map<uint64_t, int> memo;
static bool ok(const St& t) {
    if (blk) { if (t.run > (t.X ? t.kap + 1 : t.kap)) return false; }  // blkhalf (NOT proved; illustration): blocks of kappa + 1, kappa
    else if (t.run > (t.X ? 2 * t.kap + 1 : 2 * t.kap)) return false;   // L1
    if (RB >= 0 && t.ex > RB) return false;                             // budR (Lemma D)
    if (t.kap == 0 && t.run0 > 1) return false;                         // L2
    if (!t.X) {
        if (t.au == 1 && t.e > 2) return false;                         // L4 strong (rows <= 3)
        if (t.nb == 1 && t.e > 2) return false;                         // L3 with 2
        if (t.au == 2 && t.nb == 2 && t.e > 5) return false;            // m2: rows <= 7
        if (t.au == 2 && t.nb == 3 && t.e > 9) return false;            // m3: rows <= 11
    }
    return true;
}
static int V(St s);
static inline void tryv(int& best, int w, St t) { t = norm(t); if (ok(t)) best = max(best, w + V(t)); }
static int V(St s) {
    if (s.fx && s.kap == 0) return 0;                                   // fxi
    uint64_t k = key(s);
    auto it = memo.find(k); if (it != memo.end()) return it->second;
    int best = 0;
    if (s.fa > 0) {
        St t = s; t.kap++; t.fa--; t.run = 0; t.run0 = 0; if (!s.X) { t.au++; } tryv(best, 1, t);            // A+ (rows - au unchanged)
        t = s; t.X = 1; t.fa--; t.run = 0; t.run0 = 0; tryv(best, 0, t);                                       // A0
    }
    if (s.X || s.kap > 0) {
        for (int isb = 1; isb >= 0; isb--) {
            St t = s;
            if (isb) { if (s.fb == 0) continue; if (s.fb == 1 && s.fa > 0) continue; t.fb--; t.nb++; }      // (b), last
            else { if (s.nb == 0) continue; }
            St n = t; n.run = isb ? 0 : s.run + 1; n.run0 = s.run0 + 1; if (!s.X) n.e = s.e + 1;
            if (RB >= 0 && !isb && n.run > s.kap + s.X) n.ex = s.ex + 1;                                   // budR: excess stage
            if (!s.X && !isb && s.au == 1 && s.nb == 1 && s.e == 1) n.fx = 1;                                // fxi trigger (rows alpha, beta, rho)
            tryv(best, 1, n);                                                                                  // new
            if (s.kap > 0) {
                bool forbid = !s.X && !isb && ((s.au == 2 && s.nb == 2 && s.e > 4) || (s.au == 1 && s.nb == 1 && s.e == 1));  // Lemma 6', abr
                if (!forbid) { St d = t; d.X = 1; d.kap--; d.run = 0; d.run0 = 0; tryv(best, 0, d); }       // down
            }
            if (s.X && isb) { St z = t; z.run = 0; tryv(best, 0, z); }                                          // beta without effect
        }
    }
    if (s.fa == 0) {
        if (s.kap == 1) best = min(best, s.fb == 0 ? 2 : 4);              // l45
        best = min(best, cap(s.kap, s.fb == 0));
    }
    memo[k] = best;
    return best;
}
int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: own_count SCEN S\n"); return 2; }
    scen = argv[1]; int S = atoi(argv[2]); int GONLY = argc > 3 ? atoi(argv[3]) : -1; blk = (scen == "blkhalf");
    if (scen.rfind("bud", 0) == 0) { RB = atoi(scen.c_str() + 3); if (RB < 0 || RB > 62) { fprintf(stderr, "budget out of range\n"); return 2; } }
    if (S > 250) { fprintf(stderr, "S too large for the key\n"); return 2; }
    memo.reserve(1u << 24);
    for (int tot = 2; tot <= S; tot++)
        for (int g = 1; g < tot; g++) {
            if (GONLY > 0 && g != GONLY) continue;
            int h = tot - g; St s{0, 0, g, h, 0, 0, 0, 0, 0, 0, 0};
            printf("%d %d %d\n", g, h, V(s));
        }
    fprintf(stderr, "states %zu\n", memo.size());
    return 0;
}
