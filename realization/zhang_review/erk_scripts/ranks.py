"""e_j = dim span of stage weight vectors Phi(t), |t|-1 <= j (Phi(leaf)=1, Phi([t1..tm]) = prod A Phi(ti)).
Usage: python3 ranks.py file [maxgrade]   (file: lines 'a i j v', 'b i v')"""
import sys, mpmath as mp
mp.mp.dps = 110
def load(fn):
    A = {}; b = {}; n = 0
    for l in open(fn):
        l = l.split('#')[0].split()
        if not l: continue
        if l[0] == 'a': i, j = int(l[1]), int(l[2]); A[(i, j)] = mp.mpf(l[3]); n = max(n, i)
        elif l[0] == 'b': b[int(l[1])] = mp.mpf(l[2]); n = max(n, int(l[1]))
    M = [[A.get((i+1, j+1), mp.mpf(0)) for j in range(n)] for i in range(n)]
    return M, [b.get(i+1, mp.mpf(0)) for i in range(n)]
def trees(maxsize):
    # rooted trees as sorted tuples of children, by size
    T = {1: [()]}
    for s in range(2, maxsize+1):
        out = set()
        def parts(rem, minkey, acc):
            if rem == 0: out.add(tuple(sorted(acc))); return
            for k in range(1, rem+1):
                for t in T[k]:
                    key = (k, t)
                    if minkey is not None and key < minkey: continue
                    parts(rem-k, key, acc+[key])
        parts(s-1, None, [])
        T[s] = sorted(out)
    return T
def main(fn, maxg=12, tol=mp.mpf('1e-45')):
    A, b = load(fn); n = len(A)
    c = [mp.fsum(r) for r in A]
    Av = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i+1)) for i in range(n)]
    T = trees(maxg+1)
    phi = {}; Aphi = {}
    basis = []; dims = []
    def add(v):
        w = list(v)
        nv = mp.sqrt(mp.fsum(x*x for x in w))
        if nv == 0: return False
        for _ in range(2):
            for q in basis:
                d = mp.fsum(x*y for x, y in zip(w, q)); w = [x-d*y for x, y in zip(w, q)]
        nw = mp.sqrt(mp.fsum(x*x for x in w))
        if nw > tol*nv:
            basis.append([x/nw for x in w]); return True
        return False
    minres = []
    for s in range(1, maxg+2):
        for t in T[s]:
            v = [mp.mpf(1)]*n
            for (k, ch) in t:
                av = Aphi[(k, ch)]
                v = [x*y for x, y in zip(v, av)]
            phi[(s, t)] = v; Aphi[(s, t)] = Av(v)
            if len(basis) < n: add(v)
        dims.append(len(basis))
    print(fn.split('/')[-1], 'n=%d' % n, 'a11=%s c1=%s b1=%s ann=%s cn=%s bn=%s' % tuple(mp.nstr(x, 6) for x in (A[0][0], c[0], b[0], A[n-1][n-1], c[n-1], b[n-1])))
    zr = [i+1 for i in range(n) if all(A[i][j] == 0 for j in range(n))]
    print('  zero rows:', zr, ' e_j (j=grade 0..%d):' % maxg, dims)
if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12)
