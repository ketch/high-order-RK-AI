"""High precision: refine a symmetric solution, build both parts stage by stage, join, write the tableau.
python3 hp.py 14_25 start.npy out.txt        (start: parameters of sym25.py)
python3 hp.py 13_22 start.npy out.txt        (start: parameters of the half '4x 5x 5x 6r 6x 6x')"""
import sys, itertools, numpy as np, mpmath as mp
from scipy.linalg import qr
import engine as E, resid as Z
from resid import dot, null, orth
import build13 as B
mp.mp.dps = 90
W = [[mp.mpf(float(x)) for x in r] for r in E.W]
def half(moves, y):
    th = iter(y); o = Z.Opening(8, next(th))
    for j, kind in moves:
        U = o.U[j]; r = 2*len(o.U[j-1])
        x = o.newroot(j, [mp.mpf(0)]+[q for _, q, _ in o.log[-(len(o.U[j-1])-2):]]) if kind == 'r' else next(th)
        M = [[dot(a, v) for v in U] for a in o.mat(j, x)] if r else []
        N = orth(null(M, len(U))) if M else [[mp.mpf(int(a == b)) for a in range(len(U))] for b in range(len(U))]
        assert len(N) == (1 if kind == 'r' else len(U)-r); w = W[0][:j]
        for i in range(1, len(N)): s = next(th); w = [a+s*b for a, b in zip(w, W[i])]
        uw = [dot(v, w) for v in U]; co = [mp.fsum(dot(n, uw)*n[i] for n in N) for i in range(len(U))]; k = mp.sqrt(dot(co, co))
        o.cut(j, x, [mp.fsum(q*v[i] for q, v in zip(co, U))/k for i in range(j)])
    return o
def form(f, g): return mp.fsum(a*b*mp.beta(i+2, j+2) for i, a in enumerate(f) for j, b in enumerate(g))
def eqs(name, o):
    U = o.U[6]
    if name == '13_22': return [form(U[a], U[b]) for a in range(3) for b in range(a+1)]
    s = [[form(a, b) for b in U] for a in U]; t = [[form(a, Z.tx(b, 0)) for b in U] for a in U]; i = [[form(a, Z.J(b)) for b in U] for a in U]
    return [s[0][0]*s[1][1]-s[0][1]*s[1][0], t[0][1]-t[1][0], i[0][0], i[1][1], i[0][1]]
def refine(name, mv, y):
    for k in range(15):
        r = eqs(name, half(mv, y)); m = max(map(abs, r)); print('  refine', k, mp.nstr(m, 3), flush=True)
        if m < mp.mpf(10)**(-70): return y
        h = mp.mpf(10)**(-28); Jm = mp.matrix(len(r), len(y))
        for j in range(len(y)):
            y2 = list(y); y2[j] += h
            for i, v in enumerate(eqs(name, half(mv, y2))): Jm[i, j] = (v-r[i])/h
        d = Jm.T*mp.lu_solve(Jm*Jm.T, -mp.matrix(r)); y = [a+b for a, b in zip(y, d)]
    raise RuntimeError('no convergence')
def join(S1, S2, p, q, out, note):
    """q: index (from 0) in the right half, before reflection, of the stage with the same node as its stage 2"""
    n1, n2 = len(S1.c), len(S2.c); O = lambda M: np.array(M, dtype=object); A1, c1 = O(S1.A), O(S1.c)
    A2 = O([[S2.A[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]); c2 = O([1-x for x in reversed(S2.c)])
    d = min(abs(x-y) for x in c1 for y in c2); print('smallest node distance between the parts', mp.nstr(d, 4)); assert d > 1e-4
    N = n1*n2+n2+n1; wrd = [''.join(w) for L in range(p) for w in itertools.product('AC', repeat=L) if not w or w[-1] == 'A']
    def rows(words, A1, A2, c1, c2, one):
        col, row = {'': one(n1)}, {'': one(n2)}
        def gc(w):
            if w not in col: col[w] = A1 @ gc(w[1:]) if w[0] == 'A' else c1*gc(w[1:])
            return col[w]
        def gr(w):
            if w not in row: row[w] = gr(w[:-1]) @ A2 if w[-1] == 'A' else gr(w[:-1])*c2
            return row[w]
        out = []
        for w in words:
            M = 0*np.outer(one(n2), one(n1))
            for i, l in enumerate(w):
                if l == 'A': M = M+np.outer(gr(w[:i]), gc(w[i+1:]))
            out.append(np.concatenate([M.ravel(), gr(w), gc(w)]))
        return out
    def extra(A2, c2):
        R = []
        for a in range(n2): e = np.zeros(N, dtype=A2.dtype)+0*A2[0, 0]; e[a*n1:(a+1)*n1] += 1; e[n1*n2:n1*n2+n2] = A2[a]; e[n1*n2+a] -= c2[a]; R.append(e)
        return R
    def rhs(w):
        pol = [mp.mpf(1)]
        for l in reversed(w): pol = [mp.mpf(0)]+([a/(i+1) for i, a in enumerate(pol)] if l == 'A' else pol)
        return mp.fsum(a/(i+1) for i, a in enumerate(pol))
    fl = lambda M: M.astype(float); En = np.array(extra(fl(A2), fl(c2))+rows(wrd, fl(A1), fl(A2), fl(c1), fl(c2), np.ones))
    for _ in range(3): En /= np.linalg.norm(En, axis=1)[:, None]; En /= np.linalg.norm(En, axis=0)
    _, R, piv = qr(En.T, mode='economic', pivoting=True); dg = np.abs(np.diag(R)); print('unknowns', N, 'equations', len(En), 'pivots', dg[0], '..', dg[-1]); sel = sorted(piv[:N])
    ex = extra(A2, c2); wl = [wrd[i-n2] for i in sel if i >= n2]; mr = [ex[i] for i in sel if i < n2]+rows(wl, A1, A2, c1, c2, lambda n: O([mp.mpf(1)]*n))
    u = list(mp.lu_solve(mp.matrix([list(r) for r in mr]), mp.matrix([mp.mpf(0)]*(N-len(wl))+[rhs(w) for w in wl])))
    A21 = O(u[:n1*n2]).reshape(n2, n1); z = O(u[n1*n2:n1*n2+n2]); b1 = u[-n1:]; b2 = O([mp.mpf(1)]*n2)
    print('z', [mp.nstr(x, 3) for x in z])
    for s in range(n2):                        # repair: z_s = 0; an earlier stage k of part 2 with the same node and z_k != 0 (NOTES, Section 3)
        if abs(z[s]) > mp.mpf(10)**(-40): continue
        k = next(k for k in range(s) if abs(c2[k]-c2[s]) < mp.mpf(10)**(-60) and abs(z[k]) > mp.mpf(10)**(-40)); print('repair: stage', n1+s+1, 'with stage', n1+k+1)
        z[s] = z[k]; A21[s] = A21[s]+A21[k]; A2[s] = A2[s]+A2[k]; A2[:, k] = A2[:, k]-A2[:, s]; b2[k] -= b2[s]
    assert all(abs(A2[i, j]) < mp.mpf(10)**(-40) for i in range(n2) for j in range(i, n2))
    assert min(abs(x) for x in z) > 1e-14; n = n1+n2; A = [[mp.mpf(0)]*n for _ in range(n)]
    for i in range(n1):
        for j in range(i): A[i][j] = A1[i, j]
    for i in range(n2):
        for j in range(n1): A[n1+i][j] = A21[i, j]/z[i]
        for j in range(i): A[n1+i][n1+j] = A2[i, j]*z[j]/z[i]
    b = b1+[x*y for x, y in zip(b2, z)]; print('max |a|', mp.nstr(max(abs(x) for r in A for x in r), 5), 'max |b|', mp.nstr(max(map(abs, b)), 5))
    with open(out, 'w') as fo:
        fo.write(f'# {n} stages, caterpillar conditions (linear problems y\'=M(t)y) of order {p}; numerical, 65 digits. {note}\n')
        for i in range(n):
            for j in range(i): fo.write(f'a {i+1} {j+1} {mp.nstr(A[i][j], 65)}\n')
        for i in range(n): fo.write(f'b {i+1} {mp.nstr(b[i], 65)}\n')
if __name__ == '__main__':
    name, start, out = sys.argv[1:4]; mv = E.A13 if name == '13_22' else E.X('4x 5x 5x 6r 6x 6x 7x'); p = int(name[:2])
    y = refine(name, mv, [mp.mpf(float(x)) for x in np.load(start)]); o = half(mv, y); print('dim U_1..U_7', [len(o.U[j]) for j in range(1, 8)])
    S1, S2 = B.half(o, mp.mpf('0.31')), B.half(o, o.log[3][1])
    if name == '14_25':
        U = o.U[6]; v = max(U, key=lambda f: max(abs(form(f, g)) for g in U)); nu = [mp.fsum(a*mp.beta(i+2, j+1) for i, a in enumerate(v)) for j in range(1, 8)]; k = max(map(abs, nu)); S1.stage(7, mp.mpf(1)/2, [a/k for a in nu], mp.mpf('0.37'))
    join(S1, S2, p, 5, out, 'Source: hp.py '+name+'. Symmetric reduced system.')
