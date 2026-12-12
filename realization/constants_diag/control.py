"""control.py: controls for bounds_big.py (laptop, about 30 s).
 1. 'stored12' (the count table of bounds13: g + h <= 12) reproduces figures/lower_bounds.txt at p = 20..100, and so does bounds13's own fwd;
 2. 'stored' with the table 2 <= g, h <= 16 and increments up to 60 reproduces it as well;
 3. 'thm1only' (Theorem 1, growth >= 2, d_5 >= 5) reproduces the row 'with Theorem 1' of ../superlinear/PROOF.md (p = 60..1000);
 4. the result does not depend on GMAX."""
import sys, threading
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import bounds_big as BB
ROOT = HERE.parents[1]
stored = {int(l.split()[0]): int(l.split()[1]) for l in open(ROOT/'figures/lower_bounds.txt') if l[0] != '#'}
def run(scen, HT, KMAX, GMAX, fl=None):
    T = BB.ntable(scen, HT); fl = fl if fl is not None else ({9: 14, 10: 17} if scen != 'thm1only' else {})
    sp = scen != 'thm1only'
    D5, P5 = BB.dp(T, 5, KMAX, fl, GMAX, special=sp); D7, _ = BB.dp(T, 7, KMAX, fl, GMAX, special=sp)
    return BB.stage_bounds(D5, D7, 2*KMAX), D5, P5
def main():
    R, D5, _ = run('stored12', 10, 50, 40)
    bad = [(p, stored[p], R[p]) for p in range(20, 101) if R[p] != stored[p]]
    print('1. stored12, p = 20..100, equal to figures/lower_bounds.txt:', not bad, bad[:10])
    sys.path.insert(0, str(HERE.parent/'growth13')); import bounds13 as B
    from count13 import make, ALL
    import count10 as c
    f = make(ALL, caps={(2, True): 6, (3, True): 12})
    T = {(g, h): f(g, h) for g in range(2, 11) for h in range(2, 11) if g + h <= 12}
    N = lambda g, h: min(T.get((g, h), 10**9), c.N1(g, h), c.N2(g, h)); ok = B.mk_ok(N)
    fw = {p: B.bound(p, B.fwd, {9: 14, 10: 17}, ok) for p in range(20, 101)}
    print('   bounds13.fwd with the same table equal to stored (no max with stored):', all(fw[p] == stored[p] for p in fw), [(p, fw[p], stored[p]) for p in fw if fw[p] != stored[p]][:5])
    R2, _, _ = run('stored', 16, 50, 60)
    bad = [(p, stored[p], R2[p]) for p in range(20, 101) if R2[p] != stored[p]]
    print('2. stored, table g,h <= 16, GMAX 60, p = 20..100 equal to stored:', not bad, bad[:10])
    R3, _, _ = run('thm1only', 2, 500, 120)
    print('3. thm1only at p = 60, 80, 100, 200, 500, 1000:', [R3[p] for p in (60, 80, 100, 200, 500, 1000)], ' PROOF.md: [139, 199, 267, 699, 2669, 7487]')
    R4, _, _ = run('stored', 16, 500, 200)
    R5, _, _ = run('stored', 16, 500, 120)
    print('4. stored, KMAX 500: GMAX 120 vs 200 equal:', R4 == R5, ' p = 200, 500, 1000:', [R4[p] for p in (200, 500, 1000)])
threading.stack_size(1 << 28); t = threading.Thread(target=main); t.start(); t.join()
