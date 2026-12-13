"""The degree-69 cut I on rational lines S(lam) = S0 + lam*S1, exactly over Q, with my own circuit (lib.py).

For each line: Res(F,B)(lam) (degree <= 201), Res(D,E)(lam) (<= 24), J4(lam) (<= 4) by exact interpolation at
integer nodes (degree bound + extra check nodes); then exact division
  I_line = Res(F,B) / (Res(D,E)^3 J4^15),
its degree, and the multiplicities of the roots of J4 and Res(D,E) in Res(F,B).
usage: python3 i_lines.py cgpt            (ChatGPT's recorded line, compared with its recorded factor)
       python3 i_lines.py random SEED     (a random line with entries in 1..109, like the recorded one)
       python3 i_lines.py transverse      (ChatGPT's transverse Hankel example S_{j+1} = 1+2^j+3^j, S_7 += lam)
"""
import json
import random
import sys
import time
from fractions import Fraction
import sympy as sp
from lib import resultants_at, interpolate, pdivmod, pmul, ppow, deg, peval

ROOT = __file__.rsplit('/', 1)[0] or '.'
CGPT_FACTORS = ROOT + '/../../../cgpt/order14-24/interior/end_checks/factors/prefix-invariant.jsonl'


def line_polys(S0, S1, extra=6):
    xs = list(range(-105, 202 - 105 + extra))       # 202 + extra integer nodes
    vals = []
    for x in xs:
        vals.append(resultants_at([Fraction(a) + x * Fraction(b) for a, b in zip(S0, S1)]))
    out = []
    for k, bound in ((0, 201), (1, 24), (2, 4)):
        ys = [v[k] for v in vals]
        P = interpolate(xs[:bound + 1], ys[:bound + 1])
        assert all(peval(P, x) == y for x, y in zip(xs[bound + 1:], ys[bound + 1:])), 'degree bound violated'
        out.append(P)
    return out


def mult(P, Q):
    """multiplicity of the squarefree polynomial Q in P"""
    n = 0
    while True:
        q, r = pdivmod(P, Q)
        if any(r):
            return n
        P, n = q, n + 1


def analyse(S0, S1, label):
    t0 = time.time()
    R, RDE, J4 = line_polys(S0, S1)
    den = pmul(ppow(RDE, 3), ppow(J4, 15))
    I, rem = pdivmod(R, den)
    print('[X] %s: deg Res(F,B) = %d, deg Res(D,E) = %d, deg J4 = %d; Res(F,B) divisible by Res(D,E)^3 J4^15: %s; '
          'deg I = %d  (%.1f s)' % (label, deg(R), deg(RDE), deg(J4), not any(rem), deg(I), time.time() - t0))
    l = sp.Symbol('l')
    Jsym = sp.Poly(list(reversed([sp.Rational(x.numerator, x.denominator) for x in J4])), l)
    Rde = sp.Poly(list(reversed([sp.Rational(x.numerator, x.denominator) for x in RDE])), l)
    print('    J4 on the line squarefree:', sp.gcd(Jsym, Jsym.diff(l)).degree() == 0,
          '; Res(D,E) on the line squarefree:', sp.gcd(Rde, Rde.diff(l)).degree() == 0,
          '; gcd(J4, Res(D,E)) degree:', sp.gcd(Jsym, Rde).degree())
    # exact multiplicity of the J4 factor and of the Res(D,E) factor in Res(F,B)
    print('    multiplicity of J4 in Res(F,B): %d; in Res(D,E): %d; of Res(D,E) in Res(F,B): %d; of J4 in I: %d; '
          'of Res(D,E) in I: %d' % (mult(R, J4), mult(RDE, J4), mult(R, RDE), mult(I, J4), mult(I, RDE)))
    return I, R, RDE, J4


def main():
    mode = sys.argv[1]
    if mode == 'cgpt':
        rec = json.loads(open(CGPT_FACTORS).readline())
        a = sp.Symbol('a')
        S0, S1 = [], []
        for s in rec['line']:
            P = sp.Poly(sp.sympify(s), a)
            S0.append(int(P.coeff_monomial(1)))
            S1.append(int(P.coeff_monomial(a)))
        print('ChatGPT recorded line (S_1..S_7 = S0 + a S1):', S0, S1)
        I, R, RDE, J4 = analyse(S0, S1, 'recorded line')
        theirs = sp.Poly(sp.sympify(rec['factor']), a)
        mine = sp.Poly(list(reversed([sp.Rational(x.numerator, x.denominator) for x in I])), a)
        ratio = sp.cancel(theirs.as_expr() / mine.as_expr())
        print('[X] ChatGPT factor / my I on the recorded line is a nonzero constant:', ratio.is_number and ratio != 0,
              '; constant =', ratio)
        fl = sp.factor_list(mine)
        print('[X] factorization of my I on this line over Q: degrees and multiplicities',
              [(sp.Poly(f, a).degree(), m) for f, m in fl[1]])
    elif mode == 'random':
        r = random.Random(int(sys.argv[2]))
        S0 = [r.randrange(1, 110) for _ in range(7)]
        S1 = [r.randrange(1, 110) for _ in range(7)]
        print('random line, seed', sys.argv[2], ':', S0, S1)
        I, R, RDE, J4 = analyse(S0, S1, 'random line seed %s' % sys.argv[2])
        json.dump(dict(S0=S0, S1=S1, I=[str(z) for z in I], J4=[str(z) for z in J4], ResDE=[str(z) for z in RDE]),
                  open('logs/line_seed%s.json' % sys.argv[2], 'w'))
    elif mode == 'transverse':
        S0 = [1 + 2 ** j + 3 ** j for j in range(0, 7)]
        S1 = [0] * 6 + [1]
        print('transverse example: S_{j+1} = 1 + 2^j + 3^j (rank three Hankel), direction e_7')
        I, R, RDE, J4 = analyse(S0, S1, 'transverse line')
        def ord0(P):
            n = 0
            while P[n] == 0:
                n += 1
            return n
        print('[X] orders at lam = 0: J4 %d, Res(D,E) %d, Res(F,B) %d, I %d' % (ord0(J4), ord0(RDE), ord0(R), ord0(I)))


if __name__ == '__main__':
    main()
