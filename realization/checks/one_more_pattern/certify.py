"""Existence of a method of order p for linear problems: p = 13 with 22 stages, p = 14 with 25 stages (proof: CHECK.md).
python3 certify.py p start<p>.txt [out.txt] [control]
  step 1  Krawczyk's test for the reduced system of half.py; step 2  stages of both halves from the functionals (Lemma 2);
  step 3  the joined tableau (Lemma 4), all z_i != 0, repair, eta = 1; step 4  all conditions are evaluated (a test of the code, not needed for the proof).
control = shift: center moved by 1e-40 (test must fail);  control = form: one entry of the bilinear form changed by 1e-40 (must fail at the same center);
control = join: x10 moved by 1e-40 after step 1 and the tableau built anyway (the conditions in step 4 must then fail)"""
import sys, itertools
from fractions import Fraction as Fr
from math import factorial
from ivl import *
import half as H
def solve_pick(M, n, name):
    """M: list of columns (length n).  Picks n columns by elimination; returns their positions.  Choice only; nothing is proved here."""
    R = [list(map(I.mid, c)) for c in M]; left = list(range(n)); out = []
    for _ in range(n):
        k, i = max(((k, i) for k in range(len(R)) if k not in out for i in left), key=lambda t: abs(flt(R[t[0]][t[1]]))); pk = R[k]; out.append(k); left.remove(i)
        for q in range(len(R)):
            if q not in out: f = (R[q][i]/pk[i]).mid(); R[q] = [(a-f*b).mid() for a, b in zip(R[q], pk)]
    return out
def inverse(M):
    """interval inverse by Gauss-Jordan elimination; all pivots are divided by, so success proves that M is nonsingular"""
    n = len(M); R = [list(r)+[Q(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for j in range(n):
        i = max(range(j, n), key=lambda i: abs(flt(R[i][j]))); R[i], R[j] = R[j], R[i]; p = R[j][j]; R[j] = [x/p for x in R[j]]
        for k in range(n):
            if k != j: f = R[k][j]; R[k] = [x-f*y for x, y in zip(R[k], R[j])]
    return [r[n:] for r in R]
def S(it):
    r = Q(0)
    for x in it: r = r+x
    return r
vm = lambda v, M: [S(a*M[i][j] for i, a in enumerate(v)) for j in range(len(M[0]))]
mv = lambda M, v: [S(a*b for a, b in zip(r, v)) for r in M]
def integ(f): return S(x*Q(1, i+1) for i, x in enumerate(f))                       # <f>, coefficients from t^0
def pmul(f, g):
    r = [Q(0)]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = r[i+j]+a*b
    return r
Jp = lambda f: [Q(0)]+[x*Q(1, i+1) for i, x in enumerate(f)]
def Js(f): g = Jp(f); return [S(g)]+[-x for x in g[1:]]                            # integral from t to 1
tp = lambda f: [Q(0)]+list(f)
def txp(f, x): return [a-x*b for a, b in zip(tp(f), list(f)+[Q(0)])]
def cols(A, c, z, L):
    """(w(A,C)z, w^) for all words of length <= L"""
    out = lev = [(list(z), [Q(1)])]
    for _ in range(L): lev = [y for v, f in lev for y in ((mv(A, v), Jp(f)), ([a*b for a, b in zip(c, v)], tp(f)))]; out = out+lev
    return out
def rowsr(A, c, b, L):
    out = lev = [(list(b), [Q(1)])]
    for _ in range(L): lev = [y for v, f in lev for y in ((vm(v, A), Js(f)), ([a*q for a, q in zip(v, c)], tp(f)))]; out = out+lev
    return out
def build(c, st, c2, same):
    """Opening with the nodes 0, c2, c/2, c, c, then the stages st = (order, node, functional) by Lemma 2.  same: the node of stage 6 is c2."""
    h = Q(1, 2); A = [[Q(0)]*5 for _ in range(5)]; A[1][0] = c2; A[2][1] = c*c*Q(1, 8)/c2; A[2][0] = c*h-A[2][1]; A[3][1] = -(c*c*h/c2); A[3][2] = 2*c; A[3][0] = -c-A[3][1]
    A[4][0] = c*Q(1, 6); A[4][2] = c*Q(2, 3); A[4][3] = c*Q(1, 6); nd = [Q(0), c2, c*h, c, c]; z = [Q(1)]*5
    for k, (j, x, nu) in enumerate(st):
        n = len(nd); ev = lambda f: S(a*b for a, b in zip(f[1:], nu)); W = cols(A, nd, z, j-1); W = [W[i] for i in solve_pick([w[0] for w in W], n, 'phi')]
        inv = inverse([[w[0][i] for w in W] for i in range(n)])                     # columns phi(v_k); they span, so sigma and a are unique
        sg = vm([ev(txp(w[1], x)) for w in W], inv); tau = []
        for i in range(n):
            if same and k == 0 and i == 1: assert sg[1].has0(); tau.append(Q(0))      # sigma_2 = 0 exactly (CHECK.md, Lemma 2, remark)
            else: tau.append(sg[i]/(x-nd[i]))                                          # raises if the node is not new
        a = [p+q for p, q in zip(vm([ev(Jp(w[1])) for w in W], inv), vm(tau, A))]; zz = S(p*q for p, q in zip(tau, z))
        A = [r+[Q(0)] for r in A]+[a+[Q(0)]]; nd = nd+[x]; z = z+[zz]
    return A, nd, z
def main():
    p = int(sys.argv[1]); x0 = [Fr(l) for l in open(sys.argv[2]) if l[0] != '#']; ctl = [a for a in sys.argv[3:] if a in ('shift', 'form', 'join')]; outf = [a for a in sys.argv[3:] if a not in ctl]
    N = len(x0); neq = {13: 7, 14: 6}[p]; assert N == {13: 9, 14: 10}[p]; x = [Q(*t.as_integer_ratio()).mid() for t in x0]
    pv = H.Piv(); H.spaces(x, p, pv); pv.freeze(); run = lambda X, idx: H.spaces([D(v, [Q(int(i == k)) for i in idx]) for k, v in enumerate(X)], p, pv)
    # ---- step 1.  variables: the subset with the best conditioned Jacobian (a choice)
    import numpy as np
    G = np.array([[flt(g) for g in e.g] for e in run(x, range(N))[1]]); G /= np.linalg.norm(G, axis=1)[:, None]
    idx = max(itertools.combinations(range(N), neq), key=lambda q: np.linalg.svd(G[:, q])[1][-1]); print('variables', idx, 'of', N, ' smallest singular value (rows normalized) %.1e' % np.linalg.svd(G[:, idx])[1][-1])
    def jac(X): e = run(X, idx)[1]; return [q.v for q in e], [q.g for q in e]
    for it in range(8):
        v, g = jac(x); Y = [[q.mid() for q in r] for r in inverse([[q.mid() for q in r] for r in g])]; d = mv(Y, [q.mid() for q in v]); print('  Newton step %d: max |step| %.1e' % (it, max(abs(flt(q)) for q in d)))
        for k, i in enumerate(idx): x[i] = (x[i]-d[k]).mid()
    R = Q(1, 10**100); R = I(-R.hi, R.hi)
    if 'shift' in ctl: x[idx[0]] = (x[idx[0]]+Q(1, 10**40)).mid()
    if 'form' in ctl:
        B0 = H.B; H.B = lambda f, g: B0(f, g)+f[1]*g[1]*Q(1, 10**40)
    box = [v+R if i in idx else v for i, v in enumerate(x)]; fm, _ = jac(x); _, gb = jac(box); K = list(x); ok = True; worst = 0; out = False
    for a in range(neq):
        e = -S(Y[a][b]*fm[b] for b in range(neq))
        for k in range(neq): e = e+(Q(int(a == k))-S(Y[a][b]*gb[b][k] for b in range(neq)))*R
        K[idx[a]] = x[idx[a]]+e; ok = ok and K[idx[a]].inside(box[idx[a]]); out = out or K[idx[a]].lo > box[idx[a]].hi or K[idx[a]].hi < box[idx[a]].lo; worst = max(worst, e.mag())
    print('Krawczyk: box radius 1e-100, max |K - center| %.1e:' % flt(I(worst)), 'CERTIFIED, one zero in the box' if ok else 'FAILED')
    if ctl and 'join' not in ctl: assert out and not ok, 'the control should have failed'; print('control', ctl[0], 'rejected: K and the box are disjoint, so the box contains no zero'); return
    assert ok
    if 'join' in ctl: K[6] = K[6]+Q(1, 10**40)
    st, eq, nz, _ = H.spaces(K, p, pv); assert all(e.has0() for e in eq) != ('join' in ctl)
    for nm, q in nz: assert not q.has0(), nm
    print('certified nonzero:', ', '.join('%s %.1e' % (nm, flt(q)) for nm, q in nz))
    # ---- step 2
    c = K[0]; A1, c1, z1 = build(c, st, Q(31, 100), False); assert not any(q.has0() for q in z1); n1 = len(c1); print('left part: %d stages, all z_i != 0, min |z_i| %.1e' % (n1, min(abs(flt(q)) for q in z1)))
    Ar, cr, zr = build(c, st[:6] if p == 13 else st[:7], K[1], True); n2 = len(cr); Ar = [[Ar[i][j]*zr[j]/zr[i] for j in range(n2)] for i in range(n2)]; A2 = [[Ar[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]; c2 = [1-q for q in reversed(cr)]; b2 = [Q(1)]*n2
    assert all(not (a-b).has0() for a in c1 for b in c2); print('no common node of the two parts, smallest distance %.1e' % min(abs(flt(a-b)) for a in c1 for b in c2))
    # ---- step 3
    m = 5 if p == 13 else 6; assert 2*m+1 <= p-1; V = cols(A1, c1, z1, m); V = [V[i] for i in solve_pick([w[0] for w in V], n1, 'phi')]; Pi = inverse([[w[0][i] for w in V] for i in range(n1)])
    U = rowsr(A2, c2, b2, m); U = [U[i] for i in solve_pick([w[0] for w in U], n2, 'psi')]; Ps = inverse([w[0] for w in U])            # sum_k Ps[i][k] psi(u_k) = e_i
    up = [[S(Ps[i][k]*(U[k][1][d] if d < len(U[k][1]) else Q(0)) for k in range(n2)) for d in range(m+1)] for i in range(n2)]
    rho = []
    for i in range(n2): s = vm([integ(pmul(up[i], txp(w[1], c2[i]))) for w in V], Pi); rho.append([q/(c-c2[i]) for q, c in zip(s, c1)])
    z2 = [integ(up[i])-S(a*b for a, b in zip(rho[i], z1)) for i in range(n2)]
    Vr = [[integ(pmul(up[k], w[1]))-S(a*b for a, b in zip(rho[k], w[0])) for k in range(n2)] for w in V]                                  # right parts of the columns v eta
    A21 = [vm([integ(pmul(up[i], Jp(w[1])))-S(a*b for a, b in zip(vm(rho[i], A1), w[0]))-S(a*b for a, b in zip(A2[i], Vr[k])) for k, w in enumerate(V)], Pi) for i in range(n2)]
    b1 = vm([integ(w[1])-S(a*b for a, b in zip(b2, Vr[k])) for k, w in enumerate(V)], Pi); s = n2-2; q = n2-6
    if 'join' in ctl and not z2[s].has0(): print('control join rejected: the enclosure of z at the reflected stage 2 excludes 0, although it must vanish for a joined tableau'); return
    assert z2[s].has0() and all(not z2[i].has0() for i in range(n2) if i != s); print('right part: z_i != 0 except at stage %d (reflected stage 2); min of the others %.1e' % (n1+s+1, min(abs(flt(t)) for i, t in enumerate(z2) if i != s)))
    # repair with T = I + E_sq: the nodes of s and q are both 1 - x6 exactly, q < s
    z2[s] = z2[q]; A21[s] = [a+b for a, b in zip(A21[s], A21[q])]; A2[s] = [a+b for a, b in zip(A2[s], A2[q])]
    for i in range(n2): A2[i][q] = A2[i][q]-A2[i][s]
    b2[q] = b2[q]-b2[s]; z = z1+z2; n = n1+n2; assert not any(t.has0() for t in z); nd = c1+c2
    assert all(A2[i][j].lo == A2[i][j].hi == 0 for i in range(n2) for j in range(i, n2)); F = [r+[Q(0)]*n2 for r in A1]+[a+b for a, b in zip(A21, A2)]
    A = [[F[i][j]*z[j]/z[i] for j in range(n)] for i in range(n)]; b = [a*t for a, t in zip(b1+b2, z)]
    assert all((S(A[i])-nd[i]).has0() for i in range(n)); print('ordinary tableau with %d stages: radius of all enclosures <= %.1e, max |a| %.4g, max |b| %.4g' % (n, max(rad(t) for r in A+[b] for t in r), max(abs(flt(t)) for r in A for t in r), max(abs(flt(t)) for t in b)))
    print('nodes', ' '.join('%.6f' % flt(t) for t in nd)); eqn = [(i+1, j+1) for i in range(n) for j in range(i) if (nd[i]-nd[j]).has0()]; print('pairs of stages whose nodes are not separated:', eqn)
    # ---- step 4
    def allc(A, b):
        cnt = bad = 0; w = 0; lev = [([Q(1)]*n, [Fr(1)])]; rows = [[(j, t) for j, t in enumerate(r) if t.lo or t.hi] for r in A]; cc = [S(r) for r in A]
        for L in range(p):
            nx = []
            for v, f in lev:
                r = sum((t/(i+1) for i, t in enumerate(f)), Fr(0)); e = S(a*t for a, t in zip(b, v))-Q(r.numerator, r.denominator); cnt += 1; bad += not e.has0(); w = max(w, e.mag())
                if L < p-1: nx += [([S(t*v[j] for j, t in r) for r in rows], [Fr(0)]+[t/(i+1) for i, t in enumerate(f)]), ([a*t for a, t in zip(cc, v)], [Fr(0)]+f)]
            lev = nx
        return cnt, bad, flt(I(w))
    print('all word conditions: count %d, enclosures that exclude 0: %d, max |enclosure| %.1e' % (res := allc(A, b))); assert (res[1] > 0) == ('join' in ctl)
    if ctl: return
    A[n-1][n-2] = A[n-1][n-2]+Q(1, 10**40); A[n-1][0] = A[n-1][0]-Q(1, 10**40)
    print('control, a(n,n-1) changed by 1e-40 and a(n,1) by -1e-40: count %d, excluding 0: %d, max %.1e' % allc(A, b)); A[n-1][n-2] = A[n-1][n-2]-Q(1, 10**40); A[n-1][0] = A[n-1][0]+Q(1, 10**40)
    if outf:
        def dec(t): k = round(Fr(t.lo+t.hi, 2 << P)*10**80); return ('-' if k < 0 else '')+str(abs(k)//10**80)+'.'+str(abs(k) % 10**80).zfill(80)
        with open(outf[0], 'w') as fo:
            fo.write('# %d stages, order %d for linear problems; decimals within 1e-79 of the exact method whose existence certify.py proves\n' % (n, p))
            for i in range(n):
                for j in range(i): fo.write('a %d %d %s\n' % (i+1, j+1, dec(A[i][j])))
            for i in range(n): fo.write('b %d %s\n' % (i+1, dec(b[i])))
        assert max(rad(t) for r in A+[b] for t in r) < 1e-80
if __name__ == '__main__': main()
