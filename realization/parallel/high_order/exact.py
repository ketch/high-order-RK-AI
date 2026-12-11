"""Exact rational methods from the depth-oriented pipeline (pipe.py), as in realization/nonlinear/build/rational.py:
build modulo a large Mersenne prime with small rational parameters (nodes and functionals with denominators <= DEN),
recover the rationals, write the tableau. Usage:
  NLBITS=9689 python3 exact.py p SEED OUT DEN [n] [mode]
The order is then checked independently (realization/nonlinear/build/verify_file.py, and the testers of
realization/checks/tools via ../check_method.py-style runs)."""
import sys, os, json, time, math, random as _random
from fractions import Fraction as Fr
assert os.environ.get('NLBITS'), 'set NLBITS (e.g. 9689)'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pipe
import nl, game, plans
from nl import P
import nldepth
DEN = 9


class SmallRnd:
    """random rationals in (0,1) with small denominators, as residues (as in rational.py)"""
    def __init__(s, seed):
        s.r = _random.Random(seed)

    def randrange(s, *a):
        d = s.r.randint(3, DEN)
        return s.r.randint(1, d - 1) * pow(d, -1, P) % P


def rat(x):
    x = int(x) % P
    a, b, u, v = P, x, 0, 1
    B = math.isqrt(P // 2)
    while b > B:
        q = a // b
        a, b, u, v = b, a - q * b, v, u - q * v
    assert v and abs(v) <= B
    f = Fr(b, v)
    assert f.numerator.bit_length() + f.denominator.bit_length() < game.BITS * 9 // 10, "prime too small"
    return f


if __name__ == '__main__':
    p, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    DEN = int(sys.argv[4])
    n = int(sys.argv[5]) if len(sys.argv) > 5 else (p - 1) // 2
    mode = sys.argv[6] if len(sys.argv) > 6 else 'double'
    if len(sys.argv) > 7:                       # layer width for the fewest-layer sequences (layersearch.py)
        pipe.LAYER['W'] = int(sys.argv[7])
    if len(sys.argv) > 8:                       # JSON file of precomputed sequences (seqs.py)
        pipe.LAYER['cache'] = json.load(open(sys.argv[8]))
    import types
    fake = types.SimpleNamespace(Random=SmallRnd)
    nl.random = fake
    game.random = fake
    # failures caused by small parameters (zero denominators) are counted and the next seed is tried
    orig_fail = nl.Fail
    t = time.time()
    if mode.startswith('gens='):      # explicit generation list, e.g. gens=1,1;2,3;4,9
        gens = [tuple(map(int, g.split(','))) for g in mode[5:].split(';')]
    else:
        gens = pipe.doubling_gens(n, mode)
    res = None
    for sd in range(seed, seed + 200):
        try:
            res = pipe.method(p, gens, seeds=[sd], n=n)
            break
        except (Exception,) as x:
            print('seed', sd, 'failed:', str(x)[:120], flush=True)
    assert res is not None
    A, b, info = res
    print(info, '%.1f s' % (time.time() - t), flush=True)
    A = [[rat(x) for x in r] for r in A]
    b = [rat(x) for x in b]
    big = max(x.numerator.bit_length() + x.denominator.bit_length() for r in A + [b] for x in r)
    print('largest |a| %.3g, |b| %.3g, bits of the largest entry %d' % (
        max(abs(float(x)) for r in A for x in r), max(abs(float(x)) for x in b), big), flush=True)
    s = len(A)
    lev = []
    for i in range(s):
        lev.append(max((lev[j] + 1 for j in range(i) if A[i][j]), default=0))
    with open(out, 'w') as f:
        f.write('# explicit Runge-Kutta method, %d stages, constructed for classical order %d; exact rational coefficients\n' % (s, p))
        f.write('# depth-oriented pipeline construction (realization/parallel/high_order/pipe.py; FINDINGS 55 construction with '
                'least-level choices), dense order n = %d, e = %d, generations %s, fewest-layer width %s\n' % (info['n'], info['e'], info['gens'], pipe.LAYER['W']))
        f.write('# command: NLBITS=%d python3 exact.py %s; seed used %d\n' % (game.BITS, ' '.join(sys.argv[1:]), info['seed']))
        f.write('# depth %d (levels of the dependency graph, before removing dead stages); residual: exact (see NOTES.md)\n' % (max(lev) + 1))
        f.write("# layout: a i j value, b i value (1-based)\n")
        for i, r in enumerate(A):
            for j, x in enumerate(r):
                if x:
                    f.write('a %d %d %s\n' % (i + 1, j + 1, x))
        for i, x in enumerate(b):
            if x:
                f.write('b %d %s\n' % (i + 1, x))
    print('written', out, 'depth', max(lev) + 1)
