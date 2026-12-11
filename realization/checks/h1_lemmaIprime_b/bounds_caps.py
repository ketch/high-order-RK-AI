"""Stage bounds from the caps of Corollary 12 (a) of h1_lemmaIprime/NOTES.md, my own driver (growth14 Section 4, item 3:
add caps to count13.make and rerun the minimization of bounds13.py).  Uses only ../../growth13/count13.py (make, ALL),
../../growth13/bounds13.py (mk_ok, fwd, bwd, bound) and ../../growth10/count10.py (N1, N2, ROOT); not growth14/gains.py.
Both minimizations (forward, backward) are run and must agree.  Conditional on Theorem 11.
usage: python3 -B bounds_caps.py"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'growth13')); sys.path.insert(0, str(HERE.parents[1] / 'growth10'))
import count10 as c
from count13 import make, ALL
import bounds13 as B
INF = 10**9
R = range(18, 101)
fl = lambda p: {9: 14, 10: 17} if p >= 20 else {9: 14}
stored = {int(l.split()[0]): int(l.split()[1]) for l in open(c.ROOT / 'figures/lower_bounds.txt') if l[0] != '#'}

def table(caps):
    f = make(ALL, caps=caps)
    T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    return (lambda g, h: min(T.get((g, h), INF), c.N1(g, h), c.N2(g, h))), f

def run(name, caps):
    N, f = table(caps); ok = B.mk_ok(N)
    fw = {p: max(B.bound(p, B.fwd, fl(p), ok), stored[p]) for p in R}
    bw = {p: max(B.bound(p, B.bwd, fl(p), ok), stored[p]) for p in R}
    diff = [(p, stored[p], fw[p]) for p in R if fw[p] != stored[p]]
    print('==', name, caps)
    print('  N:', ' '.join('N(%d,%d)=%d' % (g, h, N(g, h)) for g, h in [(2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]))
    print('  forward = backward minimization:', fw == bw)
    print('  orders improved: %d, sum of gains %d, first %s; p=46,47,48: %s; p=80: %d; p=100: %d' % (
        len(diff), sum(n - o for _, o, n in diff), diff[0] if diff else '-', [fw[p] for p in (46, 47, 48)], fw[80], fw[100]))
    print('  old -> new:', ', '.join('%d: %d -> %d' % d for d in diff))
    return fw

if __name__ == '__main__':
    base = run('none (control: must reproduce the stored table)', None)
    print('  control: equal to stored at all orders 18..100:', all(base[p] == stored[p] for p in R))
    run('cap kappa=2 <= 6', {(2, True): 6})
    run('cap kappa=3 <= 12 alone', {(3, True): 12})
    run('caps kappa=2 <= 6, kappa=3 <= 12', {(2, True): 6, (3, True): 12})
    run('caps kappa (kappa+1) for kappa = 2..11', {(k, True): k * (k + 1) for k in range(2, 12)})
    # what the count uses in effect now for kappa = 2, 3 at a state with no alpha and no beta later (trace)
    f = make(ALL, trace=True)
    for gh in [(3, 2), (3, 3), (4, 2)]: print('  worst sequence without caps', gh, f(*gh))
    f = make(ALL, caps={(2, True): 6, (3, True): 12}, trace=True)
    for gh in [(3, 2), (3, 3), (4, 2)]: print('  worst sequence with caps 6, 12', gh, f(*gh))
