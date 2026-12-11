"""Stage-error profiles of a stored explicit method used as a seed: v and the numbers of new profiles at h^v, h^(v+1), ...
Same quantities as ../moderate/explicit4/prof.py (which enumerates all trees through order 9), computed instead from random
elements of the spans of the stage vectors, order by order (as in realization/checks/tools/forest_random.py), so that seeds
with 40-120 stages and v > 9 can be treated.
  For each k: T_k = span of the pairs (stage vector of a tree with k vertices, 1/gamma); F_m = span of the pairs for
  forests with m vertices (componentwise products). Error of a tree pair (u, kappa): u - kappa c^k, on the live stages.
  E_k = span of these errors. new(v) = dim E_v; new(k) = dim of (sum over j <= k, i <= k-j of c^i E_j) minus the same with j < k
  (prof.py: "profiles at h^(v+1) modulo t, ct").
python3 seedprof.py FILE STAGES [KMAX] [DPS] [SEED]    (file: lines "a i j value", "b i value")"""
import sys, random
import mpmath as mp

def load(f, n):
    A = [[mp.mpf(0)]*n for _ in range(n)]; b = [mp.mpf(0)]*n
    for l in open(f):
        w = l.split()
        if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mp.mpf(w[3])
        elif w and w[0] == 'b': b[int(w[1])-1] = mp.mpf(w[2])
    return A, b

def matvec(A, x, n): return [mp.fdot(A[i][:i], x[:i]) for i in range(n)]

class Basis:
    """incremental orthogonal basis (modified Gram-Schmidt, twice) with a relative tolerance"""
    def __init__(s, tol): s.Q = []; s.tol = tol; s.scale = mp.mpf(0)
    def add(s, x):
        nx = mp.sqrt(mp.fsum(t*t for t in x))
        if nx == 0: return False
        s.scale = max(s.scale, nx); y = [t/nx for t in x]
        for _ in range(2):
            for q in s.Q:
                d = mp.fdot(q, y); y = [a-d*b for a, b in zip(y, q)]
        ny = mp.sqrt(mp.fsum(t*t for t in y))
        if ny*nx < s.tol*s.scale: return False
        s.Q.append([t/ny for t in y]); return True

def main():
    f, n = sys.argv[1], int(sys.argv[2]); kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 60; rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    A, b = load(f, n); c = [mp.fsum(r) for r in A]
    live = [i for i in range(n) if abs(b[i]) > mp.mpf(10)**-30]; L = len(live)
    tol = mp.mpf(10)**(-(mp.mp.dps//3)); zt = mp.mpf(10)**(-(mp.mp.dps//2))
    print("stages %d live %d max|a| %s max|b| %s; tolerance %s" % (n, L, mp.nstr(max(abs(x) for r in A for x in r), 3), mp.nstr(max(abs(x) for x in b), 3), mp.nstr(tol, 2)), flush=True)
    rnd = lambda: mp.mpf(rng.uniform(-1, 1))
    T = {1: [(c, mp.mpf(1))]}; F = {0: [([mp.mpf(1)]*n, mp.mpf(1))]}
    ntree = {1: 1}; nfor = {0: 1}
    E = {}; v = None; acc = Basis(tol); prof = []
    for k in range(1, kmax+1):
        if k > 1:
            m = k-1
            # forests with m vertices: products of a tree with j vertices and a forest with m-j vertices
            NT = [1, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847, 1721159]
            nf = min(n+4, NT[m+1]+2)
            Fm = []
            for _ in range(nf):
                g = [mp.mpf(0)]*n; kap = mp.mpf(0)
                for j in range(1, m+1):
                    (u, ku), (w, kw) = rng.choice(T[j]), rng.choice(F[m-j]); r = rnd()
                    g = [x+r*y*z for x, y, z in zip(g, u, w)]; kap += r*ku*kw
                Fm.append((g, kap))
            # keep only an independent set (in the full space) to bound the pool size
            B = Basis(tol); F[m] = [p for p in Fm if B.add(p[0]+[p[1]])][:n+1]
            T[k] = [(matvec(A, g, n), kap/k) for g, kap in F[m]]
        Ek = []
        for u, kap in T[k]:
            e = [u[i]-kap*c[i]**k for i in live]; ref = max(max(abs(u[i]) for i in live), max(abs(kap*c[i]**k) for i in live))
            Ek.append(e if max(abs(x) for x in e) > zt*ref else [mp.mpf(0)]*L)   # zero to working precision
        big = max((abs(x) for e in Ek for x in e), default=0)
        Bk = Basis(tol); rk = sum(Bk.add(e) for e in Ek)
        line = "order %d: samples %d, largest error %s, rank of E_k %d" % (k, len(Ek), mp.nstr(big, 3), rk)
        if v is None and rk > 0: v = k
        if v is not None:
            for j in range(v, k):                       # c^i E_j with j + i = k: the old profiles times powers of c
                for e in E[j]: acc.add([x*c[s]**(k-j) for x, s in zip(e, live)])
            before = len(acc.Q)
            for e in Ek: acc.add(e)
            E[k] = Ek; new = len(acc.Q)-before; prof.append(new)
            line += ", new profiles %d (total %d)" % (new, len(acc.Q))
        print(line, flush=True)
        if v is not None and (k >= v+4 or len(acc.Q) >= L): break
    print("RESULT M %d live %d v %s new profiles from h^v on: %s" % (n, L, v, prof))

if __name__ == "__main__": main()
