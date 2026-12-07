"""Systems with large exact blocks, exact modulo a prime.   Run: python3 test_blocks.py 251   and   python3 test_blocks.py 1009 big
Functionals: E(i, xi): f -> i-fold integral of f from 0 to xi (i = 0: value), x1: coefficient of t."""
import sys, time
from build import *
P = int(sys.argv[1]) if len(sys.argv) > 1 else 251
inv = lambda x: pow(int(x), -1, P)
def E(i, xi, k): return [pow(xi, j + i, P)*inv(factorial(j + i)) % P for j in range(0, k + 1)]        # nu_0..nu_k
def x1(k): return [0, 1] + [0]*(k - 1)
def n0(k): return [1] + [0]*k                                                       # only nu_0 (has no effect in type I)
zero = []
def short(L): return [(c, r) for c, r in L] if len(L) < 8 else f'{len(L)} nodes, e.g. {L[:3]}'
def extend(S, res, name):
    """try every node of the field: which new functionals could the next stage have?"""
    Fs = S.F(S.k + 1); out = {}
    for lev, nm in ((S.k + 2, 'V_{k+2}'), (S.k + 1, 'V_{k+1}')):
        out[nm] = [(c, r) for c in range(P) for r in [S.new_possible(c, lev, res['Z'], Fs)] if r]
    print('   nodes c (of all', P, 'in the field) at which a new stage is possible, with the number of new functionals:', {a: short(b) for a, b in out.items()}); return out
def case(name, k, ty, nb, steps, seed, ext=True):
    o = int(ty < 3); S = Sys(P, k, o, seed); S.base(nb, ty == 1); t = time.time()
    for c, lev, targets, tag in steps: S.add(c, lev, targets, tag)
    ok = S.f2(); res = analyze(S, ok)
    print(f"{name}: k = {k}, type {'I'*ty}, {len(S.d)} stages, (F2) {ok}, dim F_j = {res['dims']}, g = {res['g']}, h = {res['h']}, N = {res['N']}")
    for (s, kd, c, kap), x in zip(res['events'], S.log[nb:]): print(f'   stage {s+1}: {x:14s} {kd:12s} node {c:4d} kappa {kap}')
    m = max(res['runs'], key=lambda r: r[2]); print('   largest exact block: (kappa, X != 0, new stages) =', m)
    if ext: extend(S, res, name)
    print(f'   {time.time()-t:.1f} s', flush=True); return S, res
def block3(k, xi, c):
    e = lambda i: E(i, xi, k)
    return [(c[0], k, [e(3)], 'E3'), (xi, k+1, [e(2)], 'E2'), (c[1], k, [n0(k)], 'zero'), (c[2], k+1, [n0(k)], 'zero'),
            (xi, k+2, [e(1), n0(k)], 'E1'), (xi, k+2, [e(0), n0(k)], 'E0'), (0, k+2, [x1(k), n0(k)], 'x1')]
def top(k, xi, mu):
    """functionals supported near degree k: r = (nu_{k-1}, nu_k) = (1, xi), s1: nu_k = 1, s2: nu_1 = 1, nu_k = mu (the case j_0 = k in Lemma 4)"""
    v = lambda **a: [a.get('n%d' % (k - j), 0) if j > 1 else a.get('one', 0) if j == 1 else 0 for j in range(k + 1)]
    return [(9, k, [v(n1=1, n0=xi)], 'r'), (xi, k+1, [v(n0=1)], 's1'), (0, k+1, [v(one=1, n0=mu)], 's2')]
if __name__ == '__main__':
    big = 'big' in sys.argv
    if not big:
        for k, o, nb in ((7, 1, 72), (5, 3, 42), (6, 2, 75), (6, 3, 75)):
            e = lambda i, xi: E(i, xi, k)
            case('ladder', k, o, nb, [(9, k, [e(2, 5)], 'E2'), (5, k+1, [e(1, 5)], 'E1'), (5, k+2, [e(0, 5)], 'E0')], 1)
            if k == 5: continue
            case('two ladders', k, o, nb, [(9, k, [e(2, 5)], 'E2(5)'), (11, k, [e(2, 7)], 'E2(7)'), (5, k+1, [e(1, 5)], 'E1(5)'), (7, k+1, [e(1, 7)], 'E1(7)'),
                                           (5, k+2, [e(0, 5)], 'E0(5)'), (7, k+2, [e(0, 7)], 'E0(7)')], 2)
            case('block of three with kappa = 1', k, o, nb, block3(k, 5, (9, 11, 13)), 4)      # with seed 3 the random coefficient of a target is 0 in type II
            case('down stage', k, o, nb, [(9, k, [e(2, 5)], 'E2'), (11, k, [e(1, 5)], 'E1'), (5, k+1, [e(1, 5)], 'E1'), (5, k+2, [e(0, 5)], 'E0')], 4)
            if o < 3: case('functionals near degree k', k, o, nb, top(k, 5, 0), 5)
    else:
        P = 1009; k = 9; e = lambda i, xi: E(i, xi, k)                              # P is read by inv, E and extend
        case('block of five with kappa = 2', k, 1, 262, [(9, k, [e(3, 5)], 'E3(5)'), (10, k, [e(3, 7)], 'E3(7)'), (5, k+1, [e(2, 5)], 'E2(5)'), (7, k+1, [e(2, 7)], 'E2(7)'),
             (11, k, [n0(k)], 'zero'), (13, k+1, [n0(k)], 'zero'), (5, k+2, [e(1, 5), n0(k)], 'E1(5)'), (7, k+2, [e(1, 7), n0(k)], 'E1(7)'),
             (5, k+2, [e(0, 5), n0(k)], 'E0(5)'), (7, k+2, [e(0, 7), n0(k)], 'E0(7)'), (0, k+2, [x1(k), n0(k)], 'x1')], 6, ext=False)
