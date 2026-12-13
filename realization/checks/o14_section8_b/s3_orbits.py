"""Step 3: the finite orbits of README Sec. 8 ('Checking the finite orbits'), own code.

Usage: python s3_orbits.py CANDFILE [PSTART]
CANDFILE: lines 'm<TAB>a(b)' (sympy syntax).  For each irreducible a and m: R(k) = Res_b(a, P_m)
over Z, factored; for each factor H != k, k-1 (multiplicity one, or a linear): a degree-one place
(p, B, K); the six middle rows mod p (rank must be 4) give the partner g; the eight opening tests
of README Sec. 6 at the opposite end (v = g, F2 row B(J^2 h, J f_phys)); a planted-zero control
for each failed test at the same multidegree; the endpoint-end tests for information.
"""
import sys, pickle, time
import sympy as S
import flint
from s8lib import b, k, Fcoef
from flintutil import to_fl, to_sym, factors
import opening_tests as OT

Pm = {m: S.sympify(v) for m, v in pickle.load(open('Pm.pkl', 'rb')).items()}
CTX = flint.fmpz_mpoly_ctx.get(('b', 'k'), 'lex')


def mid_rows_modp(f, p):
    rows = []
    for a, d in ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)):
        row = []
        for j in range(1, 6):
            s = 0
            for i, fi in enumerate(f):
                if fi % p == 0:
                    continue
                n = i + d + a
                s += fi * OT.FT[i] * OT.FT[n] * OT.FT[j] * pow(OT.FT[i + d] * OT.FT[n + j + 1], -1, p)
            row.append(s % p)
        rows.append(row)
    return rows


def kernel_modp(rows, p):
    M = flint.nmod_mat(rows, p)
    rk = M.rank()
    R, rr = M.rref()
    ncol = 5
    piv = []
    for i in range(rr):
        for j in range(ncol):
            if int(R[i, j]) % p:
                piv.append(j)
                break
    free = [j for j in range(ncol) if j not in piv]
    if len(free) != 1:
        return rk, None
    fj = free[0]
    g = [0] * ncol
    g[fj] = 1
    for i, pj in enumerate(piv):
        g[pj] = (-int(R[i, fj])) % p
    for row in rows:
        assert sum(x * y for x, y in zip(row, g)) % p == 0
    return rk, g


def nmod_from_sym(expr, var, p):
    P = S.Poly(S.expand(expr), var)
    co = [int(S.Rational(x).p * pow(int(S.Rational(x).q), -1, p)) % p for x in reversed(P.all_coeffs())]
    return flint.nmod_poly(co, p)


def simple_roots(P, p):
    """Simple roots mod p of an nmod_poly."""
    out = []
    if P.degree() <= 0:
        return out
    dP = P.derivative()
    for fac, e in P.factor()[1]:
        if fac.degree() == 1 and e == 1:
            r = (-int(fac[0]) * pow(int(fac[1]), -1, p)) % p
            if int(dP(r)) % p:
                out.append(r)
    return out


def find_place(a_sym, H_sym, m, pstart):
    P = Pm[m]
    lca = int(S.Poly(a_sym, b).LC())
    lcH = int(S.Poly(H_sym, k).LC())
    for p in S.primerange(pstart, 20000):
        if lca % p == 0 or lcH % p == 0:
            continue
        Ap = nmod_from_sym(a_sym, b, p)
        Hp = nmod_from_sym(H_sym, k, p)
        for K in simple_roots(Hp, p):
            if K in (0, 1):
                continue
            PK = nmod_from_sym(P.subs(k, K), b, p)
            gg = Ap.gcd(PK)
            if gg.degree() != 1:
                continue
            B = (-int(gg[0]) * pow(int(gg[1]), -1, p)) % p
            if B not in simple_roots(Ap, p):
                continue
            return p, B, K
    raise ValueError('no place found')


def orbit_factors(a_sym, m):
    A = to_fl(a_sym, ('b', 'k'))
    Pf = to_fl(Pm[m], ('b', 'k'))
    R = A.resultant(Pf, 'b')
    assert not R.is_zero()
    out = []
    for H, e in factors(R):
        Hs = S.expand(to_sym(H))
        if Hs in (k, k - 1, -k, 1 - k):
            continue
        out.append((Hs, e))
    return out


def run(cands, pstart):
    total = {1: [], 2: []}
    allok = True
    for m, a_sym in cands:
        t0 = time.time()
        a_deg = S.degree(a_sym, b)
        for H, e in orbit_factors(a_sym, m):
            dH = S.degree(H, k)
            if not (e == 1 or a_deg == 1):
                print('  !! multiplicity', e, 'for nonlinear a', m, a_sym, 'H degree', dH, flush=True)
                allok = False
                continue
            p, B, K = find_place(a_sym, H, m, pstart)
            f = [int(S.Rational(Fi.subs(b, B)).p * pow(int(S.Rational(Fi.subs(b, B)).q), -1, p)) * pow(K, 5 - i, p) % p
                 for i, Fi in enumerate(Fcoef(m))]
            rk, g = kernel_modp(mid_rows_modp(f, p), p)
            if rk != 4:
                print('  middle rank', rk, 'at', m, a_sym, p, B, K, '-> no partner (rank 5) or rank < 4', flush=True)
                allok = allok and rk == 5
                if rk == 5:
                    total[m].append(dH)
                continue
            gv = [0] + g                    # g_0 = 0
            Jf = [0] + [f[i] * pow(i + 1, -1, p) % p for i in range(6)]
            Jg = [0] + [gv[i] * pow(i + 1, -1, p) % p for i in range(6)]
            res = OT.all_eight(gv, Jf, p)
            failed = [kk for kk, v in res.items() if v[0]]
            notex = [kk for kk, v in res.items() if not v[0]]
            # planted controls at the same multidegree
            ctl_bad = []
            for kk, v in res.items():
                if v[0]:
                    okp, _, _ = OT.run_test(kk[0], kk[1], gv, Jf, p, planted=True, Dfixed=v[1])
                    if okp:
                        ctl_bad.append(kk)
            endp = OT.all_eight(f, Jg, p)
            endp_open = [kk[0] + kk[1] for kk, v in endp.items() if not v[0]]
            label = 'EXCLUDED' if not notex and not ctl_bad else 'NOT EXCLUDED'
            if label != 'EXCLUDED':
                allok = False
            total[m].append(dH)
            print('  m', m, 'a deg', a_deg, 'H deg', dH, 'mult', e, 'place', (p, B, K), 'opposite:', label,
                  'degrees', sorted({str(v[1]) for v in res.values() if v[0]}),
                  'not excluded', notex, 'planted controls full rank (bad)', ctl_bad,
                  '| endpoint-end tests not excluded:', endp_open, flush=True)
        print(' a =', a_sym if a_deg < 8 else '(degree %d)' % a_deg, 'm', m, 'time %.1f' % (time.time() - t0), flush=True)
    print('orbits by m: counts', {m: len(v) for m, v in total.items()}, 'degree sums',
          {m: sum(v) for m, v in total.items()}, 'max', max(max(v) for v in total.values() if v), flush=True)
    print('degrees', total, flush=True)
    print('ALL EXCLUDED' if allok else 'SOME NOT EXCLUDED', flush=True)


if __name__ == '__main__':
    cands = []
    for line in open(sys.argv[1]):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        m, a = line.split('\t')
        cands.append((int(m), S.expand(S.sympify(a))))
    run(cands, int(sys.argv[2]) if len(sys.argv) > 2 else 1009)
