// window17.cpp P: exhaustive enumeration modulo P of the stages 16, 17 (the stages that belong to both ends) for order 17 with 32 stages.  Own program; Proposition 5 of order17_32/NOTES.md is not built in.
// Data of one end: nodes c16, c17, a = a_(17,16), columns u, B (values at 16, 17), numbers ka, b, rh; all values modulo P, up to the scaling of stage 17 (first nonzero number of (a, u17, B17) is 1) and of u, B at stage 16.
// Facts used:  (R3) CB = 2AB+ka Cu-b u-rh Au at 16 and 17;  Zu = ZB = 0 at 17, Z = A^2-CA+AC (A^2 gives 0 there);  the dimensions of the tails:
//   T7: T_7(15) = <B,u>: 2, 1, 1 at 15, 16, 17 (the row (B,u) of stage 16 is not 0, that of 17 is a multiple of it);
//   T8: T_8(15) = <B,u,Cu,AB,Au>: 5, 4, 3 (the rows of the stages 16, 17 are independent);
//   U:  u16 != 0 (Corollary 4; it uses the polynomial tS);   M: not C nu = 2A nu (f, om not both 0).
// For every solution nu = B-mu u (mu = B16/u16), z = c16, and f, om are fitted, not computed from the formulas of the text: all pairs (f, om) with C nu = 2A nu+f(C-z)u+om Au modulo (R3) as a relation of the five columns.
// Output: the set of patterns (coupled or not, c16 = c17 or not, z = 0 or not, f = 0 or not, om = 0 or not), for all facts and with facts removed.
// Both ends: the other end sees the nodes 1-c17, 1-c16 and the same coupling; the pairs of patterns that fit together are listed.
// X: a replacement for T8.  If a = 0, the exchanged tableau must satisfy T7, U too; if also c16 = c17, every basis change e16 -> e16+l e17 (it commutes with C) gives a tableau to which T7, U and the exchange apply.
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std; static int P, inv_[64]; typedef long long ll; static int md(ll x) { x %= P; return x < 0 ? x+P : x; }
struct Opt { bool T7, T8, U, M, X; const char *name; };
static bool t7(int B0, int u0, int B1, int u1) { return (B0 || u0) && md((ll)B0*u1-(ll)B1*u0) == 0; }
int main(int ac, char **av) { P = atoi(av[1]); for (int i = 1; i < P; i++) for (int j = 1; j < P; j++) if (i*j%P == 1) inv_[i] = j;
    Opt O[] = {{1,1,1,1,0,"all facts"}, {1,0,1,1,1,"exchanges (X) instead of T8"}, {1,0,1,1,0,"without T8"}, {0,1,1,1,0,"without T_7(17) = 1 (control)"}, {1,1,0,1,0,"without u16 != 0"}, {1,1,1,0,0,"without M"}};
    for (auto &o : O) { map<string,ll> pat; set<vector<int>> sig[4]; ll nsol = 0, bad = 0;
        for (int z = 0; z < P; z++) for (int c = 0; c < P; c++) for (int a = 0; a < 2; a++) for (int u0 = 0; u0 < 2; u0++) for (int B0 = 0; B0 < P; B0++) { if (!u0 && (o.U || B0 != 1)) continue;
            for (int u1 = 0; u1 < P; u1++) { if (!a && u1 > 1) continue; for (int B1 = 0; B1 < P; B1++) { if (!a && !u1 && B1 > 1) continue;
                int p = a*u0%P, r = a*B0%P; if (md((ll)(z-c)*p) || md((ll)(z-c)*r)) continue;                                    // Zu = ZB = 0 at 17
                bool d7 = t7(B0, u0, B1, u1); if (o.T7 ? !d7 : !(B0 || u0)) continue;
                if (o.T8) { int R0[5] = {B0, u0, z*u0%P, 0, 0}, R1[5] = {B1, u1, c*u1%P, r, p}; bool ind = false; for (int i = 0; i < 5; i++) for (int j = 0; j < i; j++) if (md((ll)R0[i]*R1[j]-(ll)R0[j]*R1[i])) ind = true; if (!ind) continue; }
                if (o.X && !a) { if (!t7(B1, u1, B0, u0) || (o.U && !u1)) continue;
                    if (c == z) { bool ok = true; for (int l = 0; l < P; l++) { int v = md(u1-(ll)l*u0), W = md(B1-(ll)l*B0); if (!t7(W, v, B0, u0) || (o.U && !v)) ok = false; } if (!ok) continue; } }
                for (int ka = 0; ka < P; ka++) for (int b = 0; b < P; b++) { if (md((ll)z*B0-(ll)ka*z%P*u0+(ll)b*u0)) continue;             // (R3) at 16
                    for (int rh = 0; rh < P; rh++) { if (md((ll)c*B1-2*r-(ll)ka*c%P*u1+(ll)b*u1+(ll)rh*p)) continue;                       // (R3) at 17
                        if (!u0) { nsol++; pat["u16 = 0"]++; continue; }
                        int mu = B0*inv_[u0]%P, nf = 0, f = 0, om = 0;
                        // C nu-2A nu-f(C-z)u-om Au = (ka-mu-f)Cu+(fz-b)u+(2mu-rh-om)Au after (R3): the coefficients of the independent columns must be 0
                        for (int f_ = 0; f_ < P; f_++) for (int o_ = 0; o_ < P; o_++) if (md(ka-mu-f_) == 0 && md((ll)f_*z-b) == 0 && md(2*mu-rh-o_) == 0) { nf++; f = f_; om = o_; }
                        if (nf != 1) { bad++; continue; }
                        if (o.M && !f && !om) continue; nsol++;
                        char s[160]; snprintf(s, 160, "%-9s %-10s %-7s  f %s 0  om %s 0", a ? "coupled" : "uncoupled", c == z ? "c17 = c16" : "c17 != c16", z ? "z != 0" : "z = 0", f ? "!=" : "= ", om ? "!=" : "= "); pat[s]++;
                        int k = om == 0 ? 0 : f == 0 ? 1 : 2; if (!om && !f) k = 3; sig[k].insert({z, c, a}); } } } } }
        printf("P = %d, %s: solutions %lld, relation (U) not of the stated form %lld\n", P, o.name, nsol, bad); for (auto &q : pat) printf("     %-58s %lld\n", q.first.c_str(), q.second);
        const char *nm[4] = {"Y1", "Y2", "neither (f, om != 0)", "f = om = 0"}; printf("   both ends:"); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { int m = 0; for (auto &v : sig[i]) m += sig[j].count({md(1-v[1]), md(1-v[0]), v[2]}); if (m) printf("  (%s, %s') %d", nm[i], nm[j], m); } puts(""); } }
