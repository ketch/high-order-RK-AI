"""B--B systems with the stage-nine rows written through their moments (low-degree form).

Usage: python3 gen_bb2.py STATE_F STATE_G SAT [CHAR] [drop=i,j,...] [mutual=9|20] [omit=GROUP,...] [order=rev|fl] [elimbeta] [extra] > file.ms
  GROUP in stateF, stateG, mutual, localF, localG (omitted entirely).
  STATE in Ia, Ib, IIa, IIb, or none (no state relation at that end); Iai, Ibi, IIai: the implicit
  identities of README Sec. 3 (no opening variables).  SAT: comma-separated nonzero groups (see NONZERO) or 'none'.

Sources (README = cgpt/order14-24/README.md):
 * Plane U = <f, D_z f>, D_z f = (t-z) f' + z f'(0) K'  (README Sec. 9).  f is the polynomial
   of W_z; the stage-nine functional N of the end on the far side of the block satisfies
   N(u) = B(Jf, u) on V_6 (README Sec. 9), so its moments are n_j = sum_i f_i i! j!/(i+j+2)!.
 * f'(0) != 0 (README Sec. 9, 'All four of the endpoint derivatives ... are nonzero'), so we
   normalize f_1 = 1 and g_1 = 1 (no other chart is needed).
 * State relations (README Sec. 3, physical units, c = c'_4 != 0, Y = c'_6, X = c'_8 = c'_9):
     Ia : N(Jh) prop. F(h), F(h) = h'(c)c + d c h'(0) (d free): m_j = n_j/(j(j-1)), j=3..6,
          satisfy m_{j+1} = c m_j.
     Ib : N((t-X)h) prop. F(h): h_j = n_{j+1} - X n_j, j=2..5, satisfy h_{j+1}/(j+1) = c h_j/j;
          N(J^2 q) = 0, q = t^2 (t-c)^2:  2 n_6 - 6 c n_5 + 5 c^2 n_4 = 0.
     IIa: N(Jh) prop. F(h), F(t^j) prop. Y^j - a c^j: m_j = n_{j+1}/(j+1), j=1..5, satisfy
          m_{j+2} = (c+Y) m_{j+1} - c Y m_j (j=1..3) and 6 m_5 - 15 c m_4 + 10 c^2 m_3 = 0.
     IIb: the same two relations for h_j = n_{j+1} - X n_j (j=1..5), and N(J^2 q) = 0 with
          q = t(t-c)(t-c/2)(t-Y): 4 n_6 - (9c+6Y) n_5 + (5c^2+15cY) n_4 - 10 c^2 Y n_3 = 0.
   These are necessary conditions (the proportionality factor may be zero).
 * Mutual equations (README Sec. 9): for a in {f, D_z f} and d in {g, D_w g}:
   B(a,d) = B(ta,d) = B(Ja,d) = 0 (README: 'all twelve equations ... must hold'), and with the
   roles of the ends exchanged B(a,td) = B(a,Jd) = 0 (README Sec. 9: U' = Ann(U + JU), 'proved
   above with the roles exchanged').  mutual=9 keeps only README's nine.
 * Local scalar identity (README Sec. 9, six coefficient rows in degrees 2..7):
   t v + y (v'(0) K - v) + s t f + y s (f'(0) K - f) - be J f = 0, v = D_z f; same for g.
"""
import sys
from math import factorial, gcd
import sympy as S
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

NAMES = (['fF%d' % i for i in range(2, 7)] + ['cF', 'YF', 'XF', 'z', 'y', 's', 'be'] +
         ['fG%d' % i for i in range(2, 7)] + ['cG', 'YG', 'XG', 'w', 'y2', 's2', 'bg'])
TN = ['T%d' % i for i in range(14)]
R, *GENS = ring(','.join(NAMES + TN), QQ)
G = dict(zip(NAMES + TN, GENS))
Kc = [R(a) for a in [0, 1, -27, 225, -825, 1485, -1287, 429]]   # K, README Sec. 1


def padd(a, b):
    n = max(len(a), len(b)); a = a + [R(0)]*(n - len(a)); b = b + [R(0)]*(n - len(b))
    return [x + y for x, y in zip(a, b)]


def pscale(a, c): return [c*x for x in a]
def tmul(a): return [R(0)] + a
def der(a): return [i*a[i] for i in range(1, len(a))] or [R(0)]
def Jint(a): return [R(0)] + [a[i]*QQ(1, i + 1) for i in range(len(a))]
def at0(a): return a[0] if a else R(0)


def pair(a, d):
    s = R(0)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(d):
                if y:
                    s += x*y*QQ(factorial(i)*factorial(j), factorial(i + j + 1))
    return s


def moments(f):
    """n_j = B(Jf, t^j), j = 1..6 (index 0 unused)."""
    return [None] + [pair(Jint(f), [R(0)]*j + [R(1)]) for j in range(1, 7)]


TABLE = {'Ibi': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
         'IIai': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}


def state_eqs(state, n, c, Y, X):
    eqs = []
    if state == 'Iai':
        # README Sec. 3, I-alpha: the four n_j/(j(j-1)), j=3..6, form a geometric progression;
        # all three minors of the two-row Hankel matrix
        m = [n[j]*QQ(1, j*(j - 1)) for j in range(3, 7)]
        return [m[1]**2 - m[0]*m[2], m[2]**2 - m[1]*m[3], m[0]*m[3] - m[1]*m[2]]
    if state in TABLE:
        # README Sec. 3, table: identities of degree 3 and 4 in the moments (a,b,c,d,e) = (n_2..n_6)
        a, b, cc, d, e = n[2], n[3], n[4], n[5], n[6]
        m3 = [cc**3, b*cc*d, b**2*e, a*d**2, a*cc*e]
        m4 = [cc**2*d**2, cc**3*e, b*d**3, b*cc*d*e, b**2*e**2, a*d**2*e]
        return [sum((x*y for x, y in zip(TABLE[state][0], m3)), R(0)),
                sum((x*y for x, y in zip(TABLE[state][1], m4)), R(0))]
    if state == 'Ia':
        m = {j: n[j]*QQ(1, j*(j - 1)) for j in range(3, 7)}
        eqs += [m[j + 1] - c*m[j] for j in (3, 4, 5)]
    elif state == 'Ib':
        h = {j: n[j + 1] - X*n[j] for j in range(2, 6)}
        eqs += [h[j + 1]*QQ(1, j + 1) - c*h[j]*QQ(1, j) for j in (2, 3, 4)]
        eqs.append(2*n[6] - 6*c*n[5] + 5*c**2*n[4])
    elif state in ('IIa', 'IIb'):
        if state == 'IIa':
            m = {j: n[j + 1]*QQ(1, j + 1) for j in range(1, 6)}
        else:
            m = {j: n[j + 1] - X*n[j] for j in range(1, 6)}
        eqs += [m[j + 2] - (c + Y)*m[j + 1] + c*Y*m[j] for j in (1, 2, 3)]
        eqs.append(6*m[5] - 15*c*m[4] + 10*c**2*m[3])
        if state == 'IIb':
            eqs.append(4*n[6] - (9*c + 6*Y)*n[5] + (5*c**2 + 15*c*Y)*n[4] - 10*c**2*Y*n[3])
    return eqs


def Dop(f, z):
    df = der(f)
    return padd(padd(tmul(df), pscale(df, -z)), pscale(der(Kc), z*at0(df)))


ELIMBETA = False
EXTRA = False


def local_rows(f, z, y, s, beta):
    if ELIMBETA:
        # Row of degree 2 is rest - beta f_1/2 with f_1 = 1: beta = 2 rest.  Substitute into the
        # other five rows (equivalent system, one variable and one equation fewer).
        rows = local_rows_raw(f, z, y, s, beta)
        b0 = 2*(rows[0] + beta*QQ(1, 2))
        assert b0.degree(beta) <= 0
        return [r.compose(beta, b0) for r in rows[1:]]
    return local_rows_raw(f, z, y, s, beta)


def local_rows_raw(f, z, y, s, beta):
    v = Dop(f, z)
    red = lambda u: padd(pscale(Kc, at0(der(u))), pscale(u, R(-1)))
    rel = padd(padd(padd(tmul(v), pscale(red(v), y)), pscale(tmul(f), s)),
               padd(pscale(red(f), y*s), pscale(Jint(f), -beta)))
    rel = rel + [R(0)]*(9 - len(rel))
    assert rel[0] == 0 and rel[1] == 0 and all(r == 0 for r in rel[8:])
    return rel[2:8]


def mutual(f, z, g, w, which):
    Df, Dg = Dop(f, z), Dop(g, w)
    if which == 9:
        eq = [pair(Jint(f), g)]
        for a in (f, Df):
            for d in (g, Dg):
                eq += [pair(a, d), pair(tmul(a), d)]
        return eq
    eq = []
    for a in (f, Df):
        for d in (g, Dg):
            eq += [pair(a, d), pair(tmul(a), d), pair(Jint(a), d), pair(a, tmul(d)), pair(a, Jint(d))]
    return eq


def endvars(state, pre):
    f = [R(0), R(1)] + [G['f%s%d' % (pre, i)] for i in range(2, 7)]
    c, Y, X = G['c' + pre], G['Y' + pre], G['X' + pre]
    return f, c, (Y if state in ('IIa', 'IIb') else None), (X if state in ('Ib', 'IIb') else None)


def build(sf, sg, sat, which=20, omit=()):
    f, cF, YF, XF = endvars(sf, 'F'); g, cG, YG, XG = endvars(sg, 'G')
    z, y, s, b1, w, y2, s2, b2 = [G[v] for v in ('z', 'y', 's', 'be', 'w', 'y2', 's2', 'bg')]
    labels = []
    eqs = []
    groups = (('stateF', state_eqs(sf, moments(f), cF, YF, XF) if sf != 'none' else []),
                   ('stateG', state_eqs(sg, moments(g), cG, YG, XG) if sg != 'none' else []),
                   ('mutual', mutual(f, z, g, w, which)),
                   ('localF', local_rows(f, z, y, s, b1)),
                   ('localG', local_rows(g, w, y2, s2, b2)))
    if EXTRA:
        # Consequences (README Sec. 9): u = D_z f + s f, D_y u = beta f - u lies in U, so
        # B(D_y u, d) = 0 for d in the opposite plane; the same with the ends exchanged.
        u1v = padd(Dop(f, z), pscale(f, s)); u2v = padd(Dop(g, w), pscale(g, s2))
        ex = [pair(Dop(u1v, y), d) for d in (g, u2v)] + [pair(a, Dop(u2v, y2)) for a in (f, u1v)]
        groups = groups + (('extra', ex),)
    for lab, E in groups:
        if lab in omit:
            continue
        for i, e in enumerate(E):
            eqs.append(e); labels.append('%s%d' % (lab, i))
    u1 = at0(der(padd(Dop(f, z), pscale(f, s))))
    u2 = at0(der(padd(Dop(g, w), pscale(g, s2))))
    adj = []
    for X, a, b in ((XF, z, y), (XG, w, y2)):
        if X is not None:
            adj += [1 - X - a, 1 - X - b]
    NONZERO = {
        'c': [v for v, st in ((cF, sf), (cG, sg)) if st != 'none'],   # c'_4 != 0 (README Sec. 3)
        'Y': [v for v in (YF, YF and YF - cF, YG, YG and YG - cG) if v is not None],  # II: Y != 0, c (Sec. 3, 6)
        'node': [z - y, w - y2],                               # simple != double node (Sec. 5)
        'spec': [1 - z - w, 1 - z - y2, 1 - y - w, 1 - y - y2],   # disjoint spectra (Sec. 5, 9)
        'der2': [u1, u2],                                      # u'(0) != 0, u = D_z f + s f (Sec. 9)
        'adj': adj,                                            # c_16 not in {y,z} (Sec. 9), beta: c'_9 = X
        'nodeprod': [(z - y)*(w - y2)],                        # the two 'node' factors with one variable
        'specprod': [(1 - z - w)*(1 - z - y2)*(1 - y - w)*(1 - y - y2)],
    }
    ti = 0
    for gname in ([] if sat == 'none' else sat.split(',')):
        for h in NONZERO[gname]:
            if h.is_ground:
                assert h != 0
                continue
            eqs.append(GENS[len(NAMES) + ti]*h - 1); labels.append('nz_%s%d' % (gname, ti)); ti += 1
    out, lab2 = [], []
    for e, l in zip(eqs, labels):
        if e == 0:
            continue
        den = 1
        for q in e.coeffs():
            den = den*int(q.denominator)//gcd(den, int(q.denominator))
        e = e*den
        cont = 0
        for q in e.coeffs():
            cont = gcd(cont, int(q.numerator))
        out.append(e*QQ(1, cont)); lab2.append(l)
    return out, lab2


def tostr(e):
    allnames = NAMES + TN
    terms = []
    for m, q in e.terms():
        mono = '*'.join(('%s^%d' % (allnames[i], a) if a > 1 else allnames[i]) for i, a in enumerate(m) if a)
        ci = int(q.numerator)
        assert q.denominator == 1
        if not mono:
            terms.append(str(ci))
        elif ci == 1:
            terms.append(mono)
        elif ci == -1:
            terms.append('-' + mono)
        else:
            terms.append('%d*%s' % (ci, mono))
    s = '+'.join(terms).replace('+-', '-')
    assert '(' not in s and '/' not in s
    return s


ORDER = None


def ms_text(polys, char, drop=()):
    keep = [P for i, P in enumerate(polys) if i not in drop]
    used = sorted({i for e in keep for m in e.monoms() for i, a in enumerate(m) if a})
    V = [(NAMES + TN)[i] for i in used]
    if ORDER == 'rev':
        V = V[::-1]
    elif ORDER == 'fl':
        V = [v for v in V if not v.startswith('f')] + [v for v in V if v.startswith('f')]
    return V, ','.join(V) + '\n' + str(char) + '\n' + ',\n'.join(tostr(P) for P in keep) + '\n'


if __name__ == '__main__':
    sf, sg, sat = sys.argv[1], sys.argv[2], sys.argv[3]
    char = int(sys.argv[4]) if len(sys.argv) > 4 else 1073741827
    drop = (); which = 20; omit = ()
    for a in sys.argv[5:]:
        if a.startswith('drop='):
            drop = tuple(int(x) for x in a[5:].split(','))
        if a.startswith('mutual='):
            which = int(a[7:])
        if a.startswith('omit='):
            omit = tuple(a[5:].split(','))
        if a.startswith('order='):
            ORDER = a[6:]
        if a == 'elimbeta':
            ELIMBETA = True
        if a == 'extra':
            EXTRA = True
    polys, labels = build(sf, sg, sat, which, omit)
    V, txt = ms_text(polys, char, drop)
    sys.stdout.write(txt)
    print('# %s/%s sat=%s vars %d eqs %d (dropped %s) maxdeg %d' % (sf, sg, sat, len(V), len(polys) - len(drop),
          [labels[i] for i in drop], max(max(sum(m) for m in P.monoms()) for P in polys)), file=sys.stderr)
