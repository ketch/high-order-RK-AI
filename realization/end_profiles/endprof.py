"""d-sequences of both ends of a stored explicit RK method (numerical rank, mpmath).
start end: E_k = span{w(A,C) e : |w| <= k};  finish end: E'_k = span{w(A^T,C) b}.  d_k = dim - (k+1), k <= p/2.
Stages that no b-row reaches (dead) are removed first (|b_i| or reach below DEAD relative).
Prints, per k, d_k and the gap: smallest accepted / largest rejected relative residual."""
import sys, mpmath as mp
mp.mp.dps = 130
DEAD = mp.mpf('1e-60'); TOL = mp.mpf('1e-40')
def read(fn):
    A = {}; b = {}; n = 0
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        f = line.split()
        if f[0] == 'a': i, j = int(f[1]), int(f[2]); A[(i-1, j-1)] = mp.mpf(f[3]); n = max(n, i)
        elif f[0] == 'b': i = int(f[1]); b[i-1] = mp.mpf(f[2]); n = max(n, i)
    return n, A, b
def prof(fn, p):
    n, A, b = read(fn)
    c = [mp.fsum(A.get((i, j), 0) for j in range(i)) for i in range(n)]
    bv = [b.get(i, mp.mpf(0)) for i in range(n)]
    # reachability backward from live weights
    scale = max(abs(x) for x in bv)
    live = [abs(bv[i]) > DEAD*scale for i in range(n)]
    for i in reversed(range(n)):
        if live[i]:
            for j in range(i):
                if abs(A.get((i, j), 0)) > DEAD*max(1, abs(A.get((i, j), 0))) and A.get((i, j), 0) != 0: live[j] = True
    idx = [i for i in range(n) if live[i]]; m = len(idx)
    Am = [[A.get((idx[r], idx[s]), mp.mpf(0)) for s in range(m)] for r in range(m)]
    cm = [c[i] for i in idx]; bm = [bv[i] for i in idx]
    def side(vec0, mul):
        basis = []; out = []; new = [];
        def add(v):
            nv = mp.sqrt(mp.fsum(x*x for x in v))
            if nv == 0: return None, 0
            w = list(v)
            for _ in range(2):
                for q in basis:
                    d = mp.fsum(w[t]*q[t] for t in range(m)); w = [w[t]-d*q[t] for t in range(m)]
            nw = mp.sqrt(mp.fsum(x*x for x in w)); r = nw/nv
            if r > TOL: basis.append([x/nw for x in w]); return True, r
            return False, r
        ok, r = add(vec0); new = [vec0]
        K = p//2
        for k in range(1, K+1):
            acc = []; rej = []; nxt = []
            for v in new:
                for u in (mul(v, 'A'), mul(v, 'C')):
                    ok, r = add(u)
                    if ok is True: acc.append(r); nxt.append(u)
                    elif ok is False: rej.append(r)
            new = nxt
            out.append((k, len(basis)-(k+1), min(acc) if acc else None, max(rej) if rej else None))
        return out
    def mulS(v, op):  # start: A v, C v
        if op == 'A': return [mp.fsum(Am[r][s]*v[s] for s in range(r)) for r in range(m)]
        return [cm[r]*v[r] for r in range(m)]
    def mulF(v, op):  # finish: A^T v, C v
        if op == 'A': return [mp.fsum(Am[s][r]*v[s] for s in range(r+1, m)) for r in range(m)]
        return [cm[r]*v[r] for r in range(m)]
    S = side([mp.mpf(1)]*m, mulS); F = side(bm, mulF)
    return n, m, S, F
if __name__ == '__main__':
    fn, p = sys.argv[1], int(sys.argv[2])
    n, m, S, F = prof(fn, p)
    f = lambda x: 'None' if x is None else mp.nstr(x, 2)
    print(f'{fn.split("/")[-1]} p={p} stages={n} useful={m}')
    print(' start  d:', ' '.join(str(d) for k, d, a, r in S), '| worst gap', f(min([a for *_, a, r in S if a] or [None])) if any(a for *_, a, r in S) else '', f(max([r for *_, r in S if r] or [mp.mpf(0)])))
    print(' finish d:', ' '.join(str(d) for k, d, a, r in F), '| worst gap', f(min([a for *_, a, r in F if a] or [None])) if any(a for *_, a, r in F) else '', f(max([r for *_, r in F if r] or [mp.mpf(0)])))
