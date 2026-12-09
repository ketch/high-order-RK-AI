"""exact35.py SYSTEM D a1,a2,a3,a4 [coord=e|S] [order=-3-1-0+2] [want=R] [primes=N] [drop=k] [modonly] [p=prime] [cache=DIR sec=80]: residues are kept in DIR, for runs in several parts     own program, no import from the repository.
Exact proof that a monomial lies in the ideal of the multihomogeneous equations of X1, X2, X3 (order18_35/NOTES.md, Section 7), over Q.
Equations from the text: r = r4 t^4+..+rD t^D;  N from the first equation;  (REC) from its definition with the Beta integrals M_k = sum h_i i! k!/(i+k+1)!  (no orthogonal polynomials);
the seven equations of (REC) are only row-reduced over Q.  Unknowns: x = (n2, r4..rD), y = (w1, f, s, g[, b]), z = (w2, e1, e2, et) [coord=e] or (w2, S, G, H) [coord=S], w = (w3, c).
Steps: 1. rank mod p1 >= R.  2. null space modulo many primes, Chinese remainders, rational reconstruction.  3. M K = 0 over the integers, for ALL rows.  4. row of the target in K is 0."""
import sys, time, ctypes, itertools, os
from fractions import Fraction as Fr
from math import factorial, gcd, comb
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LIB = os.environ.get('GAUSS', os.path.join(HERE, 'gauss.so'))
def mul(*ps):
    """product of polynomials {exponent tuple: coefficient}"""
    out = {(0,)*len(next(iter(ps[0]))): Fr(1)}
    for p in ps:
        new = {}
        for a, x in out.items():
            for b, y in p.items(): k = tuple(i+j for i, j in zip(a, b)); new[k] = new.get(k, 0)+x*y
        out = {k: v for k, v in new.items() if v}
    return out
def add(*ts):
    out = {}
    for c, p in ts:
        for k, v in p.items(): out[k] = out.get(k, 0)+Fr(c)*v
    return {k: v for k, v in out.items() if v}
def system(X, D, coord='e', drop=0):
    """returns (group sizes, names, list of generators); every generator is multihomogeneous"""
    names = [['n2']+['r%d' % i for i in range(4, D+1)], ['w1', 'f', 's', 'g']+(['b'] if X == 'X1' else []), ['w2', 'e1', 'e2', 'et'] if coord == 'e' else ['w2', 'S', 'G', 'H'], ['w3', 'c']]
    flat = [v for g in names for v in g]; nv = len(flat); V = {v: {tuple(int(i == j) for i in range(nv)): Fr(1)} for j, v in enumerate(flat)}; Z = {}
    r = lambda k: V['r%d' % k] if 4 <= k <= D else Z
    m2 = (D-1)*(D-2); a = Fr(D+1, D-2) if X == 'X1' else Fr(1, D-2); gens = []
    # f N' = G r'''-m r', coefficient of t^(k-1) divided by k;  m = m2 w1 - a f
    for k in range(2, D):
        if k == 2: fN = mul(V['f'], V['n2'])
        elif X == 'X1': fN = add((Fr(k+1, k-2), mul(V['f'], r(k)) if r(k) else Z), (-Fr(k+1, k-2), mul(V['b'], r(k+1)) if r(k+1) else Z))      # f(r_k-c r_(k+1)), fc = b
        else: fN = add((Fr(1, k-2), mul(V['f'], r(k)) if r(k) else Z))
        T = [(1, fN)]
        if r(k): T += [(-((k-1)*(k-2)-m2), mul(V['w1'], r(k))), (-a, mul(V['f'], r(k)))]
        if r(k+1): T += [((k+1)*(k-1), mul(V['s'], r(k+1)))]
        if r(k+2): T += [(-(k+2)*(k+1), mul(V['g'], r(k+2)))]
        gens.append(add(*T))
    if X == 'X1': gens.append(add((1, mul(V['f'], V['c'])), (-1, mul(V['b'], V['w3']))))
    # N_k as forms in x (X2, X3) or in x*w (X1)
    N = {}
    for k in range(2, D+1):
        if X == 'X1': N[k] = mul(V['n2'], V['w3']) if k == 2 else add((Fr(k+1, k-2), mul(V['w3'], r(k)) if r(k) else Z), (-Fr(k+1, k-2), mul(V['c'], r(k+1)) if r(k+1) else Z))
        else: N[k] = V['n2'] if k == 2 else add((Fr(1, k-2), r(k)))
    if X in ('X1', 'X2'): h = N
    else:
        h = {}
        for k in range(1, D+1): h[k] = add((k, mul(V['w3'], N[k]) if N.get(k) else Z), (-(k+1), mul(V['c'], N[k+1]) if N.get(k+1) else Z))                  # (t-c)N'
    M = {k: add(*[(Fr(factorial(i)*factorial(k), factorial(i+k+1)), h[i]) for i in h]) for k in range(1, 10)}
    if coord == 'e': W, E1, E2, ET = V['w2'], V['e1'], V['e2'], V['et']
    else: W = V['w2']; E1 = add((2, W), (-1, V['S'])); E2 = add((1, W), (-1, V['S']), (1, V['G'])); ET = add((12, W), (1, V['H']))
    rec = [add((k*(k-1), mul(W, M[k])), (-k*(k-1), mul(E1, M[k-1])), (k*(k-1), mul(E2, M[k-2])), (-1, mul(ET, M[k]))) for k in range(3, 10-drop)]
    # reduced row echelon form over Q (does not change the span)
    mons = sorted({t for q in rec for t in q}); done = []
    for t in mons:
        q = next((q for q in rec if t in q), None)
        if q is None: continue
        rec = [u for u in rec if u is not q]; q = {k: v/q[t] for k, v in q.items()}
        rec = [add((1, u), (-u.get(t, 0), q)) for u in rec]; done = [add((1, u), (-u.get(t, 0), q)) for u in done]+[q]
        if not rec: break
    assert all(not u for u in rec)                                           # for deg h0 <= 5 one of the seven equations depends on the others
    out = []
    for q in gens+done:
        L = 1
        for v in q.values(): L = L*v.denominator//gcd(L, v.denominator)
        G = 0
        for v in q.values(): G = gcd(G, int(v*L))
        out.append({k: int(v*L)//G for k, v in q.items()})
    return [len(g) for g in names], flat, out
def monos(nv, d):
    if nv == 1: return [(d,)]
    return [(i,)+t for i in range(d, -1, -1) for t in monos(nv-1, d-i)]
def matrix(sizes, gens, deg, key):
    """all products monomial*generator of multidegree deg; columns = all monomials, sorted by key"""
    cut = np.cumsum([0]+sizes); groups = [monos(s, d) for s, d in zip(sizes, deg)]
    cols = [a+b+c+d for a in groups[0] for b in groups[1] for c in groups[2] for d in groups[3]]; cols.sort(key=key); index = {m: i for i, m in enumerate(cols)}
    ptr, col, val = [0], [], []; tags = []
    for gi, q in enumerate(gens):
        t0 = next(iter(q)); dg = [sum(t0[cut[i]:cut[i+1]]) for i in range(4)]; assert all([sum(t[cut[i]:cut[i+1]]) for i in range(4)] == dg for t in q)
        rest = [a-b for a, b in zip(deg, dg)]
        if min(rest) < 0: continue
        items = list(q.items())
        for mm in itertools.product(*[monos(s, d) for s, d in zip(sizes, rest)]):
            m = mm[0]+mm[1]+mm[2]+mm[3]; row = sorted((index[tuple(map(int.__add__, m, t))], v) for t, v in items)
            col += [a for a, _ in row]; val += [b for _, b in row]; ptr.append(len(col)); tags.append((gi, m))
    return cols, index, np.array(ptr, np.int64), np.array(col, np.int32), np.array(val, np.int64), tags
def isprime(n):
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7):                                                   # enough below 3.2e9
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
lib = ctypes.CDLL(LIB); P = np.ctypeslib.ndpointer
lib.eliminate.argtypes = [ctypes.c_int, ctypes.c_int, P(np.int64), P(np.int32), P(np.int64), ctypes.c_uint32, ctypes.c_int, ctypes.c_int64, P(np.int32)]; lib.eliminate.restype = ctypes.c_int
lib.fill.restype = ctypes.c_int64; lib.kernel.argtypes = [ctypes.c_int64, P(np.int32), P(np.int32), P(np.uint32)]; lib.kernel.restype = ctypes.c_int64
def elim(ptr, col, val, n, p, want=-1, maxfill=90*10**6):
    piv = np.empty(n, np.int32); r = lib.eliminate(len(ptr)-1, n, ptr, col, val, p, want, maxfill, piv); return r, piv
def null(cap=2*10**7):
    a, b, c = np.empty(cap, np.int32), np.empty(cap, np.int32), np.empty(cap, np.uint32); k = lib.kernel(cap, a, b, c); assert k >= 0; return a[:k].copy(), b[:k].copy(), c[:k].copy()
def sub(ptr, col, val, rows):
    q = [0]; I = []
    for r in rows: I.append(np.arange(ptr[r], ptr[r+1])); q.append(q[-1]+ptr[r+1]-ptr[r])
    I = np.concatenate(I); return np.array(q, np.int64), col[I], val[I]
def ratrec(a, m, B):
    """num/den = a mod m with |num|, den <= B, or None"""
    r0, r1, s0, s1 = m, a, 0, 1
    while r1 > B: q = r0//r1; r0, r1, s0, s1 = r1, r0-q*r1, s1, s0-q*s1
    if abs(s1) > B or s1 == 0 or gcd(r1, abs(s1)) != 1: return None
    return (r1, s1) if s1 > 0 else (-r1, -s1)
def order(spec, sizes):
    """spec such as '-3-1-0+2': groups of variables in this order; -: high powers first, +: low powers first"""
    cut = np.cumsum([0]+sizes); L = [(1 if spec[i] == '+' else -1, int(spec[i+1])) for i in range(0, 8, 2)]; return lambda m: tuple(sg*e for sg, g in L for e in m[cut[g]:cut[g+1]])
if __name__ == '__main__':
    X, D, deg = sys.argv[1], int(sys.argv[2]), tuple(map(int, sys.argv[3].split(','))); opt = dict(a.split('=') if '=' in a else (a, '1') for a in sys.argv[4:]); t0 = time.time()
    sizes, names, gens = system(X, D, opt.get('coord', 'S'), int(opt.get('drop', 0))); T = {'X1': 'b'}.get(X, 'f')
    tm = [0]*len(names)
    for v, e in (('n2', deg[0]), ('w1', deg[1]-1), (T, 1), ('w2', deg[2]), ('w3', deg[3])): tm[names.index(v)] += e
    target = tuple(tm); cols, index, ptr, col, val, tags = matrix(sizes, gens, deg, order(opt.get('order', '-3-1-0+2'), sizes)); n = len(cols); m = len(ptr)-1
    o = np.argsort(-col[ptr[:-1]], kind='stable'); ptr, col, val = sub(ptr, col, val, o)                 # rows with late leading columns first (less fill)
    print(X, 'D =', D, deg, 'target', ' '.join('%s^%d' % (a, b) for a, b in zip(names, target) if b), ' rows', m, 'columns', n, 'nnz', len(col), 'largest coefficient 2^%d' % int(np.abs(val).max()).bit_length(), 'build %.1f s' % (time.time()-t0), flush=True)
    p1 = int(opt.get('p', 2147483587)); assert isprime(p1) and p1 < 2**31
    t1 = time.time(); R, piv = elim(ptr, col, val, n, p1, want=int(opt.get('want', -1))); print('  rank mod', p1, '=', R, ' k = n-R =', n-R, ' structural fill', lib.fill(), ' %.1f s' % (time.time()-t1), flush=True)
    if R < 0: sys.exit('fill limit')
    j = index[target]; free = [c for c in range(n) if piv[c] < 0]; k = n-R; rows = sorted(piv[c] for c in range(n) if piv[c] >= 0); S = sub(ptr, col, val, rows)
    if j in free: sys.exit('  the target is a free column: NOT in the row space mod p1')
    a, b, c = null(); inK = j in set(a.tolist()); print('  target in the row space mod p1:', not inK, ' nonzero entries of K mod p1:', len(a), flush=True)
    if inK or 'modonly' in opt: sys.exit()
    # null space modulo many primes, with the R independent rows only
    q = 2**31-1; sup = None; mod = 1; np_ = 0; maxp = int(opt.get('primes', 80)); t1 = time.time(); cache = opt.get('cache')
    while True:
        q -= 2
        if not isprime(q) or q == p1: continue
        fn = cache and os.path.join(cache, '%s_%d_%s_%s_%d.npz' % (X, D, '-'.join(map(str, deg)), opt.get('coord', 'S')+opt.get('order', ''), q))
        if fn and os.path.exists(fn): key, c = (lambda z: (z['key'], z['c']))(np.load(fn))
        else:
            if time.time()-t0 > float(opt.get('sec', 1e9)): sys.exit('  time limit; %d primes so far, run again' % np_)
            r2, piv2 = elim(*S, n, q, want=R)
            if r2 != R or any((piv2 < 0) != (piv < 0)): print('  prime', q, 'skipped (other pivot columns)'); continue
            a, b, c = null(); key = a.astype(np.int64)*k+b; o = np.argsort(key); key, c = key[o], c[o]
            if fn: np.savez(fn, key=key, c=c)
        if sup is None: sup = key; res = [int(v) for v in c]
        else:
            assert len(key) == len(sup) and (key == sup).all(), 'support changes'            # (an unlucky prime would stop the program here)
            iv = pow(mod, -1, q); mm = np.array([v % q for v in res], np.int64); dl = ((c.astype(np.int64)-mm) % q)*iv % q; res = [v+mod*int(w) for v, w in zip(res, dl)]
        mod *= q; np_ += 1
        # try: entries in the order of the vectors with a running common denominator
        if np_ >= 2 and (np_ % 3 == 2 or np_ >= maxp):
            from math import isqrt
            B = isqrt(mod//2) >> 10; den = [1]*k; num = [0]*len(res); ok = True; vec = (sup % k).tolist()
            probe = range(0, len(res), max(1, len(res)//200))
            if all(ratrec(res[i], mod, B) for i in probe):
                for i, v in enumerate(vec):
                    x = res[i]*den[v] % mod; x = x-mod if 2*x > mod else x
                    if abs(x) > B:
                        u = ratrec(x % mod, mod, B)
                        if u is None: ok = False; break
                        den[v] *= u[1]
                if ok:
                    for i, v in enumerate(vec): x = res[i]*den[v] % mod; num[i] = x-mod if 2*x > mod else x
                    break
        if np_ >= maxp: sys.exit('  not enough primes')
    bits = max(max(abs(x).bit_length() for x in num), max(d.bit_length() for d in den)); print('  primes used', np_, ' entries of K', len(num), ' bits after clearing denominators', bits, ' %.1f s' % (time.time()-t1), flush=True)
    # exact check over Z of ALL rows
    t1 = time.time(); K = [[] for _ in range(n)]
    for key, x, v in zip(sup.tolist(), num, vec): K[key//k].append((v, x))
    ident = all(len(K[c]) == 1 and K[c][0][0] == i and K[c][0][1] == den[i] != 0 for i, c in enumerate(free)); pl, cl, vl = ptr.tolist(), col.tolist(), val.tolist(); bad = 0
    for r in range(m):
        acc = {}
        for e in range(pl[r], pl[r+1]):
            w = vl[e]
            for v, x in K[cl[e]]: acc[v] = acc.get(v, 0)+w*x
        bad += any(acc.values())
    # control: a changed entry must be noticed
    c0 = next(c for c in range(n) if piv[c] >= 0 and K[c]); touched = 0; v0, x0 = K[c0][0]
    for r in range(m):
        t = 0
        for e in range(pl[r], pl[r+1]):
            for v, x in K[cl[e]]:
                if v == v0: t += vl[e]*(x+(1 if cl[e] == c0 else 0))
        touched += t != 0
    print('  M K = 0 over Z: rows that fail', bad, 'of', m, ' diagonal block at the free columns:', ident, ' row of the target in K is empty:', not K[j], ' (control, one entry changed: %d rows fail)' % touched, ' %.1f s' % (time.time()-t1))
    print('  RESULT:', 'PROVED over Q: the target is in the ideal' if bad == 0 and ident and not K[j] else 'not proved', ' total %.1f s' % (time.time()-t0))
