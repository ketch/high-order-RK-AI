"""Polynomial systems for explicit RKN methods with n stages and order p, with the structure of the equality cases
of NOTES.md (this folder), written as msolve input (expanded, integer coefficients, reduced modulo the prime).

Usage: python3 gen8.py p n lin|full prime out.ms [flags]
  flags (comma-separated):
    bhat0      b = d (I - C)   (substituted)
    c<k>=<v>   node c_k := integer v (substituted); a fraction p/q is imposed as the equation q c_k - p = 0
    R<i>_<j>   c_j := c_i (substituted)
    START      equations A1 = c^2/2 (use with c1=0)
    END        equations rho_0 := d A - d (I-C)^2 / 2 = 0 (use with c<n>=1 and bhat0)
    FF         columns, branch "not START": (c_k - c_1) nu0_k = 0, nu1 = (c_1/3) nu0
    TF         columns, branch "START": (c_k - c_2) nu1_k = 0, nu2 = (c_2/2) nu1
    ROWS       rows, branch "not END": (c_k - c_n) rho0_k = 0, (1-c_n)^2 rho1_k = 2 p_1(c_n) rho0_k
    ROWSE<i>   rows, branch "END": (c_k - c_i) rho1_k = 0, rho2_k = lam rho1_k (new unknown lam)
    NU0z<ks>, RH0z<ks>  (nu_0)_k = 0, (rho_0)_k = 0 for the stages k listed as digits (cases of FF, ROWS)
    K1only     no stage k >= 2 has c_k = c_1: nu0_k = 0 for k >= 2 (a case of FF)
    NZ...      inequations by Rabinowitsch variables z<m>: NZc<k>, NZ1-c<k>, NZd<k>, NZr0_<k>, NZr1_<k>
               (c_k != 0, c_k != 1, d_k != 0, (rho_0)_k != 0, (rho_1)_k != 0)
  nu_j := A C^j 1 - c^{j+2}/((j+1)(j+2));  rho_j := d C^j A - d p_j(C),  p_j(t) = [(1-t) - (1-t^{j+2})/(j+2)]/(j+1).
build() returns the polynomials over Q (used by the controls)."""
import sys
from fractions import Fraction
from functools import reduce
from math import lcm
import sympy as sp
from rkn_trees import trees_upto, rho, rhs_d, rhs_b, make_phi, is_linear


def pj(j, t):
    return ((1 - t) - (1 - t ** (j + 2)) / sp.Integer(j + 2)) / sp.Integer(j + 1)


def build(p, n, mode, flags):
    A = [[sp.Integer(0)] * n for _ in range(n)]
    avars = []
    for i in range(n):
        for j in range(i):
            A[i][j] = sp.Symbol(f'a{i+1}_{j+1}'); avars.append(A[i][j])
    c = [sp.Symbol(f'c{i+1}') for i in range(n)]
    d = [sp.Symbol(f'd{i+1}') for i in range(n)]
    b = [sp.Symbol(f'b{i+1}') for i in range(n)]
    lam = sp.Symbol('lam')
    subs = {}
    eqs = []           # extra equations (before substitution)
    uselam = False
    fixeqs = []
    for item in flags:
        if not item:
            continue
        if item == 'bhat0':
            for i in range(n):
                subs[b[i]] = d[i] * (1 - c[i])
        elif item.startswith('R') and '_' in item:
            i, j = map(int, item[1:].split('_'))
            assert i < j
            subs[c[j - 1]] = c[i - 1]
        elif item.startswith('c') and '=' in item:
            k, v = item.split('=')
            if '/' in v:                      # rational value: equation q c_k - p = 0 (positive controls)
                fv = Fraction(v)
                fixeqs.append(fv.denominator * sp.Symbol(k) - fv.numerator)
            else:
                subs[sp.Symbol(k)] = sp.Integer(int(v))
        elif item.startswith('NU0z') or item.startswith('RH0z'):
            pass
        elif item in ('START', 'END', 'FF', 'TF', 'ROWS', 'K1only', 'C4a', 'C4b', 'C5a', 'C5b', 'R4a', 'R4b', 'R5a', 'R5b') \
                or item.startswith('ROWSE') or item.startswith('NZ'):
            pass
        else:
            raise SystemExit('unknown flag ' + item)
    Cv = lambda k: [ci ** k for ci in c]
    Amul = lambda v: [sum(A[i][j] * v[j] for j in range(i)) for i in range(n)]
    nu = lambda k: [Amul(Cv(k))[i] - c[i] ** (k + 2) / sp.Integer((k + 1) * (k + 2)) for i in range(n)]
    rhoj = lambda k: [sum(d[i] * c[i] ** k * A[i][j] for i in range(n)) - d[j] * pj(k, c[j]) for j in range(n)]
    for item in flags:
        if item == 'START':
            eqs += [Amul([1] * n)[i] - c[i] ** 2 / 2 for i in range(n)]
        elif item == 'END':
            eqs += rhoj(0)
        elif item == 'FF':
            n0, n1 = nu(0), nu(1)
            eqs += [(c[k] - c[0]) * n0[k] for k in range(n)]
            eqs += [n1[k] - c[0] / 3 * n0[k] for k in range(n)]
        elif item == 'K1only':           # no stage k >= 2 has c_k = c_1, so (FF) nu0_k = 0 for k >= 2
            n0 = nu(0)
            eqs += [n0[k] for k in range(1, n)]
        elif item.startswith('NU0z'):     # (nu_0)_k = 0 for the listed stages k (digits)
            n0 = nu(0)
            eqs += [n0[int(ch) - 1] for ch in item[4:]]
        elif item.startswith('RH0z'):     # (rho_0)_k = 0 for the listed stages k (digits)
            r0 = rhoj(0)
            eqs += [r0[int(ch) - 1] for ch in item[4:]]
        elif item == 'TF':
            n1, n2 = nu(1), nu(2)
            eqs += [(c[k] - c[1]) * n1[k] for k in range(n)]
            eqs += [n2[k] - c[1] / 2 * n1[k] for k in range(n)]
        elif item == 'ROWS':
            r0, r1 = rhoj(0), rhoj(1)
            cn = c[n - 1]
            eqs += [(c[k] - cn) * r0[k] for k in range(n)]
            eqs += [(1 - cn) ** 2 * r1[k] - 2 * pj(1, cn) * r0[k] for k in range(n)]
        elif item.startswith('ROWSE'):
            i = int(item[5:])
            r1, r2 = rhoj(1), rhoj(2)
            eqs += [(c[k] - c[i - 1]) * r1[k] for k in range(n)]
            eqs += [r2[k] - lam * r1[k] for k in range(n)]
            uselam = True

    # rank-2 conditions (dimension 2 of F_4, F_5, Fhat_4, Fhat_5), split into two cases each:
    # C4a: A nu0 = 0; C4b: nu2 = al nu0 + be A nu0;  C5a: A nu1 = 0; C5b: nu3 = al nu1 + be A nu1;
    # R4a: rho0 A = 0; R4b: rho2 = ga rho0 + de rho0 A;  R5a: rho1 A = 0; R5b: rho3 = ga rho1 + de rho1 A
    al, be, ga, de = sp.symbols('al be ga de')
    rankvars = []
    rowA = lambda r: [sum(r[i] * A[i][j] for i in range(n)) for j in range(n)]
    for item in flags:
        if item in ('C4a', 'C4b', 'C5a', 'C5b'):
            v = nu(0) if item[1] == '4' else nu(1)
            Av_ = Amul(v)
            if item[2] == 'a':
                eqs += Av_
            else:
                w2 = nu(2) if item[1] == '4' else nu(3)
                eqs += [w2[k] - al * v[k] - be * Av_[k] for k in range(n)]
                rankvars += [al, be]
        elif item in ('R4a', 'R4b', 'R5a', 'R5b'):
            r = rhoj(0) if item[1] == '4' else rhoj(1)
            rA = rowA(r)
            if item[2] == 'a':
                eqs += rA
            else:
                r2 = rhoj(2) if item[1] == '4' else rhoj(3)
                eqs += [r2[k] - ga * r[k] - de * rA[k] for k in range(n)]
                rankvars += [ga, de]

    # inequations (Rabinowitsch): NZc<k> (c_k != 0), NZ1-c<k> (c_k != 1), NZd<k> (d_k != 0),
    # NZr0_<k> ((rho_0)_k != 0), NZr1_<k> ((rho_1)_k != 0); each adds an unknown z<m> and z<m> * expr - 1 = 0
    zvars = []
    for item in flags:
        if not item.startswith('NZ'):
            continue
        t = item[2:]
        if t.startswith('c'):
            ex = c[int(t[1:]) - 1]
        elif t.startswith('1-c'):
            ex = 1 - c[int(t[3:]) - 1]
        elif t.startswith('d'):
            ex = d[int(t[1:]) - 1]
        elif t.startswith('r0_'):
            ex = rhoj(0)[int(t[3:]) - 1]
        elif t.startswith('r1_'):
            ex = rhoj(1)[int(t[3:]) - 1]
        else:
            raise SystemExit('unknown flag ' + item)
        z = sp.Symbol(f'z{len(zvars) + 1}')
        zvars.append(z)
        eqs.append(z * ex - 1)

    def S(e):
        e = sp.sympify(e)
        for _ in range(4):
            e = e.subs(subs)
        return sp.expand(e)
    phi = make_phi(A, c, one=sp.Integer(1))
    polys = []
    for t in trees_upto(p):
        if mode == 'lin' and not is_linear(t):
            continue
        v = phi(t)
        for w, rhs, use in ((d, rhs_d(t), True), (b, rhs_b(t), rho(t) <= p - 1)):
            if use:
                polys.append(S(sum(w[i] * v[i] for i in range(n)) - sp.Rational(rhs.numerator, rhs.denominator)))
    polys += [S(e) for e in eqs + fixeqs]
    vars_ = avars + c + d + b + ([lam] if uselam else []) + rankvars + zvars
    vars_ = [v for v in vars_ if v not in subs]
    out = []
    for e in polys:
        if e == 0:
            continue
        P = sp.Poly(e, *vars_, domain='QQ')
        den = reduce(lcm, [int(sp.Rational(co).q) for co in P.coeffs()], 1)
        P = sp.Poly(P.as_expr() * den, *vars_, domain='ZZ')
        out.append(P)
    # remove duplicates (up to sign)
    seen, res = set(), []
    for P in out:
        key = tuple(sorted(P.terms()))
        key2 = tuple(sorted((P * -1).terms()))
        if key in seen or key2 in seen:
            continue
        seen.add(key); res.append(P)
    return vars_, res, subs


def fmt(P, vars_, prime):
    terms = []
    for mon, co in P.terms():
        co = int(co)
        if prime:
            co %= prime
            if co == 0:
                continue
        m = '*'.join(f'{x}^{k}' if k > 1 else f'{x}' for x, k in zip(vars_, mon) if k > 0)
        terms.append(f'{co}*{m}' if m else f'{co}')
    s = '+'.join(terms).replace('+-', '-')
    assert '(' not in s and ')' not in s
    return s if s else '0'


if __name__ == '__main__':
    p, n, mode, prime, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
    flags = sys.argv[6].split(',') if len(sys.argv) > 6 else []
    vars_, polys, _ = build(p, n, mode, flags)
    lines = [fmt(P, vars_, prime) for P in polys]
    lines = [l for l in lines if l != '0']
    with open(out, 'w') as f:
        f.write(','.join(str(v) for v in vars_) + '\n')
        f.write(f'{prime}\n')
        f.write(',\n'.join(lines) + '\n')
    print(f'{out}: {len(vars_)} variables, {len(lines)} polynomials, max degree {max(P.total_degree() for P in polys)}, '
          f'characteristic {prime}, flags {",".join(flags)}')
