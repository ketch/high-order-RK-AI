// count_big.cpp: C++ port of count_big.py (the event model of ../growth13/count13.py, flags ALL, with the same exact state
// reduction), for tables N(g,h) with g + h <= S.  Validated against count_big.py by test_cpp.py.
// usage: count_big SCEN S > table.txt      SCEN: none | stored | thm11 | H1 | capk | cap0 | capkF | cap0F | noflags | blkhalf (hypothetical L1, illustration only)
// output lines "g h N" for 1 <= g, h, g + h <= S.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <pthread.h>
#include <cstdint>
using namespace std;
static string SCEN; static bool FL = true; static bool BLKHALF = false; static bool BUD = false; static int RB = 0;   // BUD: scenario budR (block_count, Lemma D): total excess over kappa + X of all exact blocks <= RB   // all flags of ALL on (last, m2, m3, l45, fxi, abr); "noflags" switches all off
static const int AUC = 3, BUC = 4, NAC = 12;  // rows {(2,2): 7, (2,3): 11}: AUC = max(3, 2+1) = 3, BUC = max(3, 3+1) = 4, NAC = max(4, 11+1) = 12
struct St { int X, kap, fr, bl, bu, run, run0, au, na, fxi, ex; };
static inline St canon(St s) {
    s.run0 = min(s.run0, 2);
    if (s.X) { s.bu = min(s.bu, 1); s.au = -1; s.na = -1; }
    else { s.bu = min(s.bu, BUC); s.au = min(s.au, AUC); s.na = min(s.na, NAC); }
    return s;
}
static inline uint64_t key(const St& s) {
    // kap, fr, bl < 256; run < 512; small fields packed
    uint64_t k = (uint64_t)s.X;
    k = k*256 + s.kap; k = k*256 + s.fr; k = k*256 + s.bl; k = k*8 + s.bu; k = k*512 + s.run; k = k*4 + s.run0;
    k = k*8 + (s.au + 1); k = k*16 + (s.na + 1); k = k*2 + s.fxi; k = k*256 + s.ex;
    return k;
}
static int rowsbound(int au, int bu) {
    if (!FL) return 1000000000;
    if (au == 2 && bu == 2) return 7;
    if (au == 2 && bu == 3) return 11;
    return 1000000000;
}
static bool allowed(const St& t) {
    if (BLKHALF) { if (t.run > (t.X ? t.kap + 1 : t.kap)) return false; }   // hypothetical: exact blocks of at most kappa + 1 (scenario blkhalf, NOT proved)
    else if (t.run > (t.X ? 2*t.kap + 1 : 2*t.kap)) return false;     // L1
    if (BUD && t.ex > RB) return false;                                 // Lemma D with excess budget RB
    if (t.kap == 0 && t.run0 > 1) return false;                         // L2
    if (!t.X) {
        int rw = t.au + t.na;
        if (t.au == 1 && rw > 3) return false;                          // L4 strong
        if (t.bu == 1 && t.na > 2) return false;                        // L3 with 2
        if (rw > rowsbound(t.au, t.bu)) return false;
    }
    return true;
}
static long capfor(int kap, bool nobeta) {
    long cp = 1000000000;
    if (SCEN == "stored" || SCEN == "blkhalf" || BUD) { if (nobeta && kap == 2) cp = 6; if (nobeta && kap == 3) cp = 12; }
    else if (SCEN == "thm11") { if (nobeta && kap >= 1) cp = (long)kap*(kap + 1); }
    else if (SCEN == "H1") { if (nobeta && kap >= 1) cp = 2*kap; }
    else if (SCEN == "capk") { if (nobeta && kap >= 1) cp = kap; }
    else if (SCEN == "cap0") { if (nobeta && kap >= 1) cp = 0; }
    else if (SCEN == "capkF") { if (kap >= 1) cp = kap; }
    else if (SCEN == "cap0F") { if (kap >= 1) cp = 0; }
    return cp;
}
static unordered_map<uint64_t, int> memo;
static int best(const St& s);
static inline void consider(int& r, int w, St t) { t = canon(t); if (allowed(t)) r = max(r, w + best(t)); }
static int best(const St& s) {
    if (s.fxi && s.kap == 0) return 0;
    uint64_t kk = key(s);
    auto it = memo.find(kk); if (it != memo.end()) return it->second;
    int r = 0;
    if (s.fr) {
        St t = s; t.kap = s.kap + 1; t.fr = s.fr - 1; t.run = 0; t.run0 = 0; if (s.X) { t.au = -1; t.na = -1; } else { t.au = s.au + 1; }
        consider(r, 1, t);                                                 // A+
        St u = s; u.X = 1; u.fr = s.fr - 1; u.run = 0; u.run0 = 0; u.au = -1; u.na = -1;
        consider(r, 0, u);                                                 // A0
    }
    if (!(!s.X && s.kap == 0)) {                                           // (a)
        for (int b = 0; b <= 1; b++) {
            if ((b && !s.bl) || (!b && !s.bu)) continue;                   // (b)
            if (b && s.bl == 1 && s.fr && FL) continue;                    // last
            int nbl = s.bl - b, nbu = s.bu + b;
            int fx = s.fxi || (FL && !s.X && !b && s.au == 1 && s.bu == 1 && s.au + s.na == 2);
            St t = s; t.bl = nbl; t.bu = nbu; t.run = b ? 0 : s.run + 1; t.run0 = s.run0 + 1; t.fxi = fx;
            if (BUD && !b && t.run > s.kap + s.X) t.ex = s.ex + 1;      // a rho new stage beyond kappa + e uses one unit of the budget
            if (s.X) { t.au = -1; t.na = -1; } else { t.na = s.na + 1; }
            consider(r, 1, t);                                             // B+ / r+
            if (s.kap) {
                bool bad = (!s.X && !b && FL && s.au == 2 && s.bu == 2 && s.au + s.na + 1 > 7);
                bad = bad || (!s.X && !b && FL && s.au == 1 && s.bu == 1 && s.au + s.na == 2);
                if (!bad) { St d = s; d.X = 1; d.kap = s.kap - 1; d.bl = nbl; d.bu = nbu; d.run = 0; d.run0 = 0; d.au = -1; d.na = -1; consider(r, 0, d); }
            }
            if (s.X && b) { St d = s; d.bl = nbl; d.bu = nbu; d.run = 0; consider(r, 0, d); }   // B0
        }
    }
    if (FL && s.kap == 1 && !s.fr) { int cap = s.bl ? 4 : 2; if (r > cap) r = cap; }           // l45
    if (!s.fr) { long cp = capfor(s.kap, s.bl == 0); if (r > cp) r = (int)cp; }
    memo[kk] = r;
    return r;
}
static int S_;
static void* run(void*) {
    memo.reserve(1 << 20);
    for (int tot = 2; tot <= S_; tot++)
        for (int g = 1; g < tot; g++) {
            int h = tot - g;
            St s{0, 0, g, h, 0, 0, 0, 0, 0, 0, 0};
            int v = best(canon(s));
            printf("%d %d %d\n", g, h, v);
        }
    fprintf(stderr, "states %zu\n", memo.size());
    return nullptr;
}
int main(int argc, char** argv) {
    SCEN = argv[1]; S_ = atoi(argv[2]);
    if (SCEN == "noflags") FL = false;
    if (SCEN == "blkhalf") BLKHALF = true;   // with the rules of "stored" otherwise
    if (SCEN.rfind("bud", 0) == 0) { BUD = true; RB = atoi(SCEN.c_str() + 3); if (RB > 250) { fprintf(stderr, "RB too large\n"); return 1; } }
    pthread_attr_t a; pthread_attr_init(&a); pthread_attr_setstacksize(&a, (size_t)4 << 30);
    pthread_t th; pthread_create(&th, &a, run, nullptr); pthread_join(th, nullptr);
    return 0;
}
