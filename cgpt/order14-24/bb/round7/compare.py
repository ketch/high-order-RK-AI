"""Check the entire fitted zero section up to a nonzero scalar, at both primes."""
import argparse
import json
from pathlib import Path
import numpy as np


def trim(f):
    n = len(f)
    while n and not f[n-1]:
        n -= 1
    return f[:n]


def divrem(f, g, p):
    f = f.copy()
    g = np.array(g, dtype=np.int64) % p
    g = trim(g)
    inv = pow(int(g[-1]), -1, p)
    q = np.zeros(max(len(f)-len(g)+1, 0), dtype=np.int64)
    for i in reversed(range(len(q))):
        q[i] = int(f[i+len(g)-1]) * inv % p
        row = f[i:i+len(g)]
        row[:] = (row - q[i]*g) % p
    return trim(q), trim(f[:len(g)-1])


def divide(f, g, p):
    q, r = divrem(f, g, p)
    if len(r):
        raise ValueError(f'nonzero remainder modulo {p} on factor of degree {len(g)-1}')
    return q


def monic(f, p):
    return f * pow(int(f[-1]), -1, p) % p


def gcd(f, g, p):
    while len(g):
        f, g = g, divrem(f, g, p)[1]
    return monic(f, p)


def check(root, p, witness):
    a = np.load(root / f'char-{p}.npy', mmap_mode='r', allow_pickle=False)
    points = json.loads((root / f'points-{p}.json').read_text())
    assert points['p'] == p and a.shape == (325, 14758) and np.any(a[:, -1])
    assert a.max() < p
    h = np.array(points['modulus'], dtype=np.int64)
    f = trim(a[0].astype(np.int64))
    assert len(h) == 13830 and len(f) == 14722 and len(trim(a[-1])) == 14748
    top = trim(a[-1].astype(np.int64))
    common = gcd(f, top, p)
    assert np.array_equal(common, np.array([0]*28+[1]))
    assert a[203,0] and a[64,-1]
    # These three rows have no common divisor, including at infinity
    # when all rows are homogenized to degree 14757.
    log = (root / 'run_logs.txt').read_text().split(f'===== charfit-{p}\n',1)[1].splitlines()
    assert log[:2] == ['proposed max degree 14757 common denominator degree 14747',
                        'all 325 coefficients agree at 39998 fibres']
    print(f'[X] p={p}, gcd(rows 0,324)=k^28, rows 203 and 64 witness primitivity and degree')
    print('[Q] 39998 distinct comparisons from the pilot log, minimum needed for lower bound 29514')
    v = divide(f, h, p)
    # The independent replay tests h, including squarefreeness. The small
    # remainder below must also be coprime to h.
    assert len(gcd(v, divrem(h, v, p)[1], p)) == 1
    try:
        bad = v.copy()
        bad[0] = (bad[0] + 1) % p
        divide(bad, [0, 1], p)
    except ValueError:
        pass
    else:
        raise AssertionError('accepted perturbed constant term')
    print(f'[M] p={p}, base degree 14757, 36 at infinity, h degree 13829 exactly once')
    # Fixed small supports, counting both scales and all branches over each root.
    fixed = [([-6,-7,6],1), ([-13,-11,-23,22],2),
             ([-1,7,-7,10],2), ([1,-3,-9,6],3),
             ([1,-6,-9,66,585,-918,360],4), ([-17,-17,18],8),
             ([-1,2],16), ([-1,-3,3],16), ([-3,2],32), ([-5,3],32)]
    unresolved = [([0,1],140), ([-1,1],104), ([-2,1],9), ([10,-15,6],42)]
    for factor, e in fixed + unresolved:
        for _ in range(e):
            v = divide(v, factor, p)
        assert len(gcd(v, np.array(factor, dtype=np.int64) % p, p)) == 1
    assert len(v) == 381
    v = monic(v, p)
    layer = gcd(v, v[1:] * np.arange(1,len(v)) % p, p)
    assert len(layer) == 191 and np.array_equal(np.convolve(layer,layer) % p, v)
    if p == 1000003:
        for group in witness['zero'][:2]:
            layer = divide(layer, group['h'], p)
        assert len(layer) == 1
        print('[M] exact product match with both residue supports of degrees 110 and 80')
    else:
        print('[M] remaining square is supported on 190 distinct roots (no transport of the two large residue lists)')
    print('[M] fixed boundary factors degree 175, double layer degree 380, residual finite degree 337; perturbation rejected')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('enable Python assertions')
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path, help='directory containing the two pilot pairs')
    args = ap.parse_args()
    witness = json.loads(Path(__file__).with_name('boundary.json').read_text())
    for prime in (1000003, 1000033):
        check(args.root, prime, witness)

