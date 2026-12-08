"""Order 6, numerical feasibility with the proved zero pattern. types: string over stages 2..s, '1' = S1 (order 1, distance >= 2),
'a' = order 2, b_j = 0 (may use S1), '0' = b_j > 0 (may not use S1). Numerical evidence only.
usage: python3 layers6.py seconds types [types ...]"""
import sys
from nnsolve import *
def zeros(types):
    s = len(types)+1; ty = {j+2: t for j, t in enumerate(types)}; Z = set()
    for j, t in ty.items():
        if t != '0': Z.add((s+1, j))
        if t == '0': Z |= {(j, k) for k in range(2, j) if ty[k] == '1'}
    return s, Z
if __name__ == '__main__':
    for types in sys.argv[2:]:
        s, Z = zeros(types); tj = TriJac(s, 6); rng = np.random.default_rng(0); t = time.time(); R = []
        while time.time()-t < float(sys.argv[1]):
            r, x = run(s, 6, Z, rng, tj, nfev=150); R.append(r)
            if r < 1e-11: print('  found', types, r); np.save('tmp/o6_%s.npy' % types, x); break
        print(types, 's=%d' % s, len(R), 'smallest residuals', ['%.1e' % v for v in sorted(R)[:4]], flush=True)
