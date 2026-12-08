"""Both methods as enclosures: halves by Lemma A, join by the linear equations of CHECK.md, Section 5, on certified bases of word columns.
The join uses neither the zeros of b nor the live stages nor interpolation. python3 build.py 18|19 [file for the tableau, midpoints with 150 digits]"""
import sys, time
from visible import *
def halves(p, G, th=None, log=print):
    tb = G['tb']; sq = lambda x: x.sqrt(); K.same.clear(); K.systems.clear(); K.worst = R(0)
    if p == 18: L = left18(K, G['k'], G['e'], G['x8'], R(Fr(17, 20)), G['xs'], R(Fr(-3, 10)), sq)
    else: w = [R(x) for x in tb['par'][1]]; D = G['dat']; L = left19(K, G['k'], G['e'], G['x8'], R(Fr(17, 20)), w[0], w[1], G['xs'], D, sq, G['y5'], G['rho'], 'v' if abs(b.mid(D['wa'])) > abs(b.mid(D['wb'])) else 'tv')
    log('   left half: %d stages, pairs of equal nodes met in Lemma A %s, smallest abs zeta %s' % (len(L.c), K.same, small(L.zeta))); n1 = len(K.same); H = right(G, th); log('   right half: %d stages, equal nodes %s, smallest abs zeta %s; %d linear systems, all with certified independent functionals; largest residual bound %s' % (len(H.c), K.same[n1:], small(H.zeta), len(K.systems), b.small(K.worst))); return L, H
def small(v): return b.small(b.least(v))
def right(G, th=None):
    hid = [R(x) for x in G['tb']['par'][-1][:7]]; H = right17(K, G['D'], hid, G['X'], G['r3'], G['r4'], lambda x: x.sqrt(), swap=len(G['tb']['b']) == 43)                    # order of the stages 15', 16' as in the stored tableau
    for l, y in zip(G['ps'], G['y']): H.stage(9, (1-y)/G['c'], moments(l, G['c'], 9))
    if th is not None: H.mix45(th)
    return H
def pick(H, k, n):
    """n words of length <= k with independent columns: (columns, polynomials); certified"""
    W = H.words(k); rows, cols = K.rank_ge([w[0] for w in W], n); return [W[i][0] for i in rows], [W[i][1] for i in rows]
def join(p, G, L, H, base=None):
    """N = p-1. Right words of length <= 8 span K^21, left words of length <= N-9 span K^nl. For e_i = psi(u_i): b u_i = (rho_i, e_i), b u_i v = B(g_i, v^)."""
    d, c = G['d'], G['c']; nl, nr = len(L.c), len(H.c); N = p-1; assert nr == 21
    if base is None: base = pick(L, N-9, nl)
    CL, PL = base; CR, PR = pick(H, 8, nr); m = N-9
    g = b.solve(list(zip(*CR)), [[int(i == j) for j in range(nr)] for i in range(nr)]); g = [[b.dot([g[w][i] for w in range(nr)], [PR[w][k] for w in range(nr)]) for k in range(9)] for i in range(nr)][::-1]          # g_i in z; reversed numbering
    A1 = [[d*x for x in r] for r in L.A]; c1 = [d*x for x in L.c]; h = H.A; A2 = [[c*h[nr-1-j][nr-1-i] for j in range(i)] for i in range(nr)]; c2 = [1-c*x for x in reversed(H.c)]; gap = min((b.val(x-y).mig() for x in c1 for y in c2), key=lambda q: float(b.small(q))); assert not gap.has0()
    mon = [moments([R(int(i == k)) for i in range(k+1)], c, 8) for k in range(m+2)]; BB = [[b.dot(gi, mon[k]) for k in range(m+2)] for gi in g]                             # B(g_i, t^k)
    dq = pw(d, m); PP = [[R(q)*dq[0]/dq[k] for k, q in enumerate(f)] for f in PL]                # polynomials of the left words in physical t (columns are the same)
    sT = lambda f, i: b.dot(f, BB[i][1:]); sJ = lambda f, i: b.dot([q/(k+1) for k, q in enumerate(f)], BB[i][1:]); s0 = lambda f, i: b.dot(f, BB[i][:-1])
    cols = [list(v) for v in CL]; S = b.solve(cols, [[sT(f, i)-c2[i]*s0(f, i) for i in range(nr)] for f in PP]); rho = [[S[a][i]/(c1[a]-c2[i]) for a in range(nl)] for i in range(nr)]
    z = [BB[i][0]-sum(rho[i], R(0)) for i in range(nr)]                                          # right entries of the column 1 = weights
    re = [[s0(f, i)-b.dot(rho[i], v) for i in range(nr)] for f, v in zip(PP, cols)]; T = []
    rA = [[b.dot(rho[i][a+1:], [A1[l][a] for l in range(a+1, nl)]) if a+1 < nl else R(0) for a in range(nl)] for i in range(nr)]
    T = [[sJ(f, i)-b.dot(rA[i], v)-(b.dot(A2[i], re[w][:i]) if i else 0) for i in range(nr)]+[sum((q/(k+1) for k, q in enumerate(f)), R(0))-sum(re[w], R(0))] for w, (f, v) in enumerate(zip(PP, cols))]
    S = b.solve(cols, T); A21 = [[S[a][i] for a in range(nl)] for i in range(nr)]; b1 = [S[a][nr] for a in range(nl)]
    A = A1+[[x/z[i] for x in A21[i]]+[A2[i][j]*z[j]/z[i] for j in range(i)] for i in range(nr)]; return dict(A=A, b=b1+z, c=c1+c2, rho=rho, b1=b1, z=z, base=base, gap=gap)
def profile(G): return [R(0)]*16+list(G['dat']['s'])+[-sum((r*s for r, s in zip(G['rho'], G['dat']['s'])), R(0))]    # t on the left 22 stages
def gram(M, t): return b.dot(M['b1'], [x*x for x in t])+sum((b.dot(r, t)*b.dot(r, t)/z for r, z in zip(M['rho'], M['z'])), R(0))
def compare(A, w, tb):
    worst = R(0)
    for r, q in zip(A+[w], tb['A']+[tb['b']]):
        assert len(r) == len(q)
        for x, y in zip(r, q):
            e = (b.val(x)-R(y)).mag()/max(1, abs(y))
            if e.mag() > worst: worst = e.mag()
    return worst
def whole(p, log=print):
    G = all18(log) if p == 18 else all19(log); tb = G['tb']; nl = 18 if p == 18 else 22; L, H = halves(p, G, log=log); Z = list(range(1, 14 if p == 18 else 16)); top = p-10
    L.words(top); K.rank_ge(L.F[5], 5); K.rank_ge(L.F[top], len(Z)+(p == 19)); log('   dim F_5 >= 5, dim F_%d >= %d on the left half' % (top, len(Z)+(p == 19)))
    X = {1, 2, 3, 5}; bad = [(o, i+1) for o, r, f in L.rows if o >= 5 for i in X if i < len(r) and not r[i].has0()]; assert not bad
    K.rank_ge([f[:9] for o, r, f in H.rows if o >= 8], 9); log('   the nine functionals of order >= 8 on the right are independent on P_8')
    K.rank_ge([moments(f, G['c'], 8) for f in (G['V'] if p == 18 else [G['V'][0], G['V'][1], G['V'][2], G['V'][4], G['V'][6]])], 5); log('   the five functionals B(.,V_i) are independent on P_8')
    j = p-11; K.rank_ge([f[:j+1] for o, r, f in L.rows if o >= j], j+1); log('   the functionals of order >= %d on the left have rank %d on P_%d, so U_%d = 0 there' % (j, j+1, j, j))
    M = join(p, G, L, H)
    if p == 19:
        t = profile(G); f = lambda th: gram(join(p, G, L, right(G, th), M['base']), t); t0 = R(tb['par'][-1][7]); u, v = t0, t0+R('1e-60'); fu, fv = f(u), f(v)
        for _ in range(4): u, v, fu = v, b.mid(v-fv*(v-u)/(fv-fu)), fv; fv = f(v)                       # secant method, midpoints
        dl = '1e-250'; lo, hi = f(v-R(dl)), f(v+R(dl)); log('   sum b t^2 at theta1 -+ %s: %s, %s; theta1 - stored theta = %s' % (dl, lo.str(5), hi.str(5), b.small(v-t0))); assert (lo*hi) < 0
        th = b.blow(v, R(dl)); G['th'] = th; H = right(G, th); M = join(p, G, L, H, M['base']); g = gram(M, t); log('   on the whole interval all denominators exclude 0 (so there is a zero); there sum b t^2 is in %s; 1-theta = %s' % (g.str(3), (1-th).str(8))); assert g.has0()
    log('   bases of words certified (left %d of length <= %d, right 21 of length <= 8); closest left and right nodes %s; smallest abs weight on the right %s' % (nl, top, b.small(M['gap']), small(M['z'])))
    log('   consistency: max abs b on Z %s, max abs rho on Z %s' % (b.small(b.biggest([M['b1'][i] for i in Z])), b.small(b.biggest([r[i] for r in M['rho'] for i in Z]))))
    rs = b.biggest([sum(r, R(0))-c for r, c in zip(M['A'], M['c'])]); log('   consistency: row sums minus nodes %s; largest radius of an entry %s' % (b.small(rs), b.small(b.biggest([x.rad() for r in M['A']+[M['b']] for x in r]))))
    log('   distance to the stored tableau, scaled: %s (%d numbers)' % (b.small(compare(M['A'], M['b'], tb)), len(M['b'])*(len(M['b'])+1)//2)); dl = (p+1)*b.dot(M['b'], [pw(x, p)[p] for x in M['c']])-1; log('   (p+1) b c^p - 1 = %s' % dl.str(8)); assert not dl.has0() and len(M['b']) == FILES[p][0]
    return G, L, H, M
if __name__ == '__main__':
    p = int(sys.argv[1]); t0 = time.time(); print('order', p); G, L, H, M = whole(p); print('   time %.1f s' % (time.time()-t0))
    if len(sys.argv) > 2:
        with open(sys.argv[2], 'w') as f:
            for i, r in enumerate(M['A']):
                for j, x in enumerate(r): f.write('a %d %d %s\n' % (i+1, j+1, b.mid(x).str(150, radius=False)))
            for i, x in enumerate(M['b']): f.write('b %d %s\n' % (i+1, b.mid(x).str(150, radius=False)))
