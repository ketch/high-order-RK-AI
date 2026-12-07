"""larger orders with power series; other widths and sites; wrong variants. Modulo PR."""
import sys, time, random
from finite import *
table = {16: 323, 20: 522, 26: 792, 30: 1058, 37: 1475, 50: 2441}
mode = sys.argv[1]
if mode == 'series':
    for p in map(int, sys.argv[2:]):
        t = time.time(); K, A, B, m = finite_method(p, cap=table.get(p, 2500)); t1 = time.time()-t
        w = first_wrong_power(A, B, [1, Fr(2, 7), Fr(5, 3)], p+2)
        print(f"p={p}: {len(A)} stages (preprint {table.get(p)}); first wrong power of h at theta = 1, 2/7, 5/3: {w}; {t1:.1f}s + {time.time()-t-t1:.1f}s", flush=True)
        assert w == [p+1]*3
if mode == 'widths':
    rnd = random.Random(5); pool = {}
    def sites(K, m):                           # random distinct sites, 0 among them, not in order
        if m not in pool:
            pool[m] = [0]+[rnd.randrange(1, PR) for _ in range(m-1)]; rnd.shuffle(pool[m])
        return pool[m]
    for widths in ([1, 2, 4], [1, 1, 3], [1, 1, 3, 3], [1, 2, 4, 1], [1, 2, 3, 2], [1, 1, 1, 4, 2], [1, 2, 4, 3], [1, 1, 1, 1, 5], [1, 2, 2, 5]):
        p = 1+sum(widths)
        for name, st in (('uniform', grid), ('random', sites)):
            K, A, B, m = finite_method(p, cap=2500, widths=widths, sites=st)
            bad = tree_residuals(K, A, B.sum(0) % PR, p+1); bd = tree_residuals(K, A, B, p, dense=True)
            ok = not sum(bad[n] for n in range(1, p+1)) and not any(bd.values()) and bad[p+1] > 0
            print(f"widths {widths}, {name} sites: p={p}, {len(A)} stages, order exactly p with dense output: {ok}", flush=True); assert ok
if mode == 'wrong':
    for variant, ps in (('noLprime', (4,)), ('childwidth', (8, 9, 10)), ('floor', (7, 8, 9, 10))):
        for p in ps:
            K, A, B, m = finite_method(p, cap=400, variant=variant)
            bad = tree_residuals(K, A, B.sum(0) % PR, p)
            print(f"wrong variant {variant}, p={p}: failing conditions by order {bad}")
if mode == 'valuation':
    # The proof of the lift needs 2k+3 >= k+r+1, that is r <= k+2 (the preprint assumes r <= k). One lift from dense order k with width r:
    for k in (1, 2, 3):
        for r in range(k, 13):
            p = k+r; K, A, B, m = finite_method(p, cap=3000, widths=[1]*(k-1)+[r], variant='wide')
            w = first_wrong_power(A, B, [1], p+1)[0]
            print(f"k={k}, width r={r} (r <= k+2: {r <= k+2}): {len(A)} stages, order wanted {p}, first wrong power of h {w}", flush=True)
            assert w == p+1 or r > k+2
