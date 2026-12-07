"""Groebner basis test over Q (hence over every field of characteristic 0) of the exclusions in Section 4 of ../../dirk/lower/NOTES.md.  Not based on chains.cpp, and not on the hand solution in 4.1-4.5:
only the rows, their equations (1), (2), the rule that D is diagonal, Lemma 4(b) ("no eigenrow") and Lemma 8 ("no three consecutive zero moments") are used.
  python3 groebner.py DIR   writes DIR/NAME.sing for all cases;  run_groebner.sh runs Singular on them
A chain is a list of rows A, B, C, ..., one ending at each of consecutive stages.  A row of level v is orthogonal to F_v; its moments are m_j = r D^j z/j!, J0 <= j <= v (J0 = 1 for type O, 0 for N).
Row r:  rA = k r + sum a_e e,  rD = l r + sum b_e e  over earlier rows e of level >= v-1;  m_{j+1}(r) = m_j(rA), (j+1) m_{j+1}(r) = m_j(rD), J0 <= j <= v-1.
(The original D is used also in type N; the index shift of the notes is not used.)
D diagonal: the entry of rD - l r at the stage of the preceding row e is (l_e - l) times an unknown y_r, and it is b_e (entry of e scaled to 1), so (l_e - l) y_r = b_e.
Normalization: a row may be changed by earlier rows of at least the same level, and scaled.  Second row of a growth by one: a = 1 (case 1), or a = 0, b = 1 (case 0; both 0 is excluded by Lemma 4(b)).
Third row: a_(first) = 0 in case 1, b_(first) = 0 in case 0.  Next rows (case 1): a = 0 except for the preceding row; this needs that the coefficient a of the preceding row on its predecessor is not 0,
which is computed first (runs *_a0).  After this, a row violates Lemma 4(b) exactly if all its remaining a, b are 0; so one of them can be scaled to 1 (branches: the first nonzero one).
Lemma 8 is imposed by a covering list of cases (function cover): some moments are 0, some nonzero (with an inverse).  Two scalings are used: all rows by a common factor (one nonzero moment is 1),
and A, D by a common factor (see the comment in the program).
Output: number of systems, and every system that has solutions over an extension of Q, with the dimension and the components in the variables k, l, a, b."""
import sys, os, itertools
from fractions import Fraction
def cover(J0, K):
    """a list of cases (zeros, nonzeros) that together contain every sequence m_J0..m_K without three consecutive zeros: in the window after the last nonzero one take the last nonzero element"""
    out = []
    def rec(p, Z, N):
        if p+3 > K: out.append((sorted(set(Z)), N)); return
        for d in (3, 2, 1):
            z = list(range(p+d+1, p+4))
            if p+d not in Z: rec(p+d, Z+z, N+[p+d])
    rec(J0-1, [], []); return out
def vinv(n):
    """inverse of the Vandermonde matrix (j^i), 0 <= i, j < n"""
    M = [[Fraction(j)**i for i in range(n)] + [Fraction(i == j) for i in range(n)] for j in range(n)]
    for c in range(n):
        q = next(r for r in range(c, n) if M[r][c]); M[c], M[q] = M[q], M[c]; M[c] = [x/M[c][c] for x in M[c]]
        for r in range(n):
            if r != c: M[r] = [x - M[r][c]*y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]
class Chain:
    """rows: list of (name, level, earlier rows, {e: fixed a}, {e: fixed b}); the first h rows have consecutive levels, each with the preceding one as the only earlier row.
    rule: names of the rows with the zero rule (growth by one at their level)"""
    def __init__(s, J0, rows, h, rule, known=()): s.J0, s.rows, s.h, s.rule, s.known = J0, rows, h, rule, known
    def text(s, tag):
        J0 = s.J0; names = [r[0] for r in s.rows]; lev = {r[0]: r[1] for r in s.rows}; par = []; eq = []; brs = []; defs = []; co = {}
        for i, (r, v, es, fa, fb) in enumerate(s.rows):
            if not es: continue
            a = {e: str(fa[e]) if e in fa else f'a{r}{e}' for e in es}; b = {e: str(fb[e]) if e in fb else f'b{r}{e}' for e in es}; co[r] = (a, b)
            par += [f'k{r}', f'l{r}'] + [x for x in list(a.values()) + list(b.values()) if x[0] in 'ab']; pr = names[i-1]
            if pr in es and f'k{pr}' in par: par.append(f'y{r}'); eq.append(f'(l{pr}-l{r})*y{r}-({b[pr]})')
            ab = list(a.values()) + list(b.values())
            if '1' not in ab: un = [x for x in ab if x != '0']; un.sort(key=lambda x: (x[0] != 'a', x[2] != pr)); brs.append([un[:i] + [f'{un[i]}-1'] for i in range(len(un))])
        top, sub = names[s.h-1], names[s.h-2]; ct = co[top][0][sub] == '1'; th = co[top][1][sub]; o = ['LIB "elim.lib";', 'LIB "primdec.lib";', 'int cnt; int bad; int st=rtimer;']
        # rows sub, top in case 1 give (j+1-th) m_{j+1} = xi m_j for the moments of top, xi = l - th k, J0 <= j < V.  Common scaling of A and D: xi = 0 or 1 (case 1), k = 0 or 1 (case 0).
        # xi = 1: either th = s is one of the integers J0+1..V; then m_j = 0 for j < s and m_j = 1/(j-s)! for j >= s after scaling.  Or ("gen") all m_j != 0; then the moments of all rows are divided by
        # those of top, and m_j/m_{j+1} = T_j = j+1-th has the inverse s_j.
        V = lev[top]; n = 0
        for br0 in (['xi=0'] + [f'th={x}' for x in range(J0+1, V+1)] + ['gen'] if ct else ['k=0', 'k=1']):
            free, defs, eq2, P, n = [], [], list(eq), list(par), n+1; up = lambda r, j: f'm{r}{j+1}'; extra = []
            if ct: P.remove(f'l{top}'); defs.append(f'poly l{top}={int(br0 != "xi=0")}+{th}*k{top};')
            if br0[:2] == 'th':
                x0 = int(br0[3:]); P.remove(th); defs = [f'poly {th}={x0};'] + defs; f = 1
                for j in range(J0, V+1): f = f*max(j-x0, 1); defs.append(f'poly m{top}{j}=' + ('0' if j < x0 else f'1/{f}') + ';')
            elif br0 == 'gen': extra = [f's{j}' for j in range(J0, V)]; eq2 += [f's{j}*({j+1}-{th})-1' for j in range(J0, V)]; defs += [f'poly m{top}{j}=1;' for j in range(J0, V+1)]; up = lambda r, j: f's{j}*m{r}{j+1}'
            else: free += [f'm{top}{j}' for j in range(J0, V+1)]
            for i in range(s.h-1, 0, -1):
                r, e = names[i], names[i-1]; a, b = co[r][0][e], co[r][1][e]; assert (a, b)[a == '0'] == '1'
                for j in range(J0, lev[e]+1):
                    x, y = f'{up(r, j)}-k{r}*m{r}{j}', f'{j+1}*{up(r, j)}-l{r}*m{r}{j}'; defs.append(f'poly m{e}{j}=' + (x if a == '1' else y) + ';'); eq2.append(f'{y}-({b})*({x})' if a == '1' else x)
            for r in names[s.h:]:
                a, b = co[r]; mu = lambda j: f'({j+1}-{th})*' if br0 == 'gen' else ''; free += [f'm{r}{j}' for j in range(J0, lev[r]+1)]
                mo = lambda e, j: up(top, j) if ct and e == sub and len(b) > 2 else f'm{e}{j}'                 # fourth and later rows: b is taken with respect to the basis sub + k_top top = (top)A, top, ... instead of sub, top, ...
                for j in range(J0, lev[r]):
                    eq2.append(f'm{r}{j+1}-{mu(j)}(k{r}*m{r}{j}' + ''.join(f'+({a[e]})*{mo(e, j)}' for e in a) + ')'); eq2.append(f'{j+1}*m{r}{j+1}-{mu(j)}(l{r}*m{r}{j}' + ''.join(f'+({b[e]})*{mo(e, j)}' for e in b) + ')')
            gs = []
            if br0 == 'gen' and len(names) > s.h:            # redundant equations, which help the computation: f_j: T_j((j+1)k-l) m_j = N_j (elimination of m_{j+1} from the two relations), and f_{j+1} with m_{j+1} = T_j(k m_j + M_j), times ((j+1)k-l)
                tri = names[s.h]; mq = lambda e, j: f'({j}-{th})' if e == tri else f'm{e}{j}'                     # third row with the known values k = 0, a = 1, b = th+1: (moment j)/m_j = j - th
                if s.known: eq2 += [f'm{tri}{j}-{mq(tri, j)}' for j in range(J0, lev[tri]+1)]
                for r in names[s.h+1:]:
                    a, b = co[r]; assert s.known
                    assert a[sub] == '0'; NN = {j: '0' + ''.join(f'+(({b[e]})-{j+1}*({a[e]}))*' + ('1' if e == sub else f'({j+1}-{th})*{mq(e, j)}') for e in b) for j in range(J0, lev[r])}; MM = {j: '0' + ''.join(f'+({a[e]})*{mq(e, j)}' for e in a if e != sub) for j in NN}
                    eq2 += [f'({j+1}-{th})*({j+1}*k{r}-l{r})*m{r}{j}-({NN[j]})' for j in NN]; six = [f'({j+2}-{th})*({j+2}*k{r}-l{r})*(k{r}*({NN[j]})+({j+1}-{th})*({MM[j]})*({j+1}*k{r}-l{r}))-({NN[j+1]})*({j+1}*k{r}-l{r})' for j in NN if j+1 in NN]
                    defs += [f'poly S{r}{i}={x};' for i, x in enumerate(six)]; W = vinv(len(six)); gs = ['0' + ''.join(f'+({W[i][j]})*S{r}{j}' for j in range(len(six))) for i in range(len(six))]; eq2 += gs        # invertible rational combinations (interpolation in j)
            eq2 += [x.replace('XI', str(int(br0 != 'xi=0'))) for x in s.known]                                          # results of earlier runs
            covers = list(itertools.product(*[cover(J0, lev[r]) if br0 != 'gen' else [([], [])] for r in s.rule])); inv = [f't{i}' for i in range(0, 1+max(sum(len(N) for _, N in pt) for pt in covers))]     # "gen": without Lemma 8
            o += [f'ring R{n}=0,({",".join(inv + extra + free[::-1] + P)}),dp; option(redSB); ideal H;'] + defs + ['ideal G=' + ',\n '.join(eq2) + ';'] + ([f'ideal GS=' + ','.join(gs) + ';'] if gs else []) + [
                 f'proc tst{n}(string nm, ideal H)' + '{ cnt++; ideal J=std(H); if(J[1]!=1){ bad++; "SOLUTIONS",nm,"dim",dim(J); ideal Q=eliminate(J,' + '*'.join(inv + extra + free + [x for x in P if x[0] == 'y']) + '); list L=minAssGTZ(Q); for(int i=1;i<=size(L);i++){ "   ",string(std(L[i])); } } }']
            for br in itertools.product(*brs):
                for pt in covers:
                    h = [x for y in br for x in y] + ([] if ct else [f'k{top}-{br0[2:]}']); nm = ' '.join([y[-1] for y in br] + [br0]); t = 0; sc = br0[:2] not in ('th', 'ge')
                    for r, (Z, N) in zip(s.rule, pt):
                        if br0 != 'gen': nm += f' {r}: zero {Z} nonzero {N}'
                        h += [f'm{r}{j}' for j in Z]
                        for j in N:
                            if sc: h.append(f'm{r}{j}-1'); sc = False                                    # common scaling of all rows
                            else: h.append(f'm{r}{j}*t{t}-1'); t += 1
                    if br0 == 'gen' and len(names) == s.h+2:                                             # split into k = 0 and k != 0 for the last row; for k != 0 a part GS of the equations already has no solutions
                        for x, y in (([f'k{names[-1]}', 't0'], 'k=0'), ([f'k{names[-1]}*t0-1'], 'k!=0')): o.append(f'H={"G" if y == "k=0" else "GS"},{",".join(h + x + inv[1:])}; tst{n}("{nm} {y}",H);')
                        continue
                    h += inv[t:]; o.append(f'H=G,{",".join(h)}; tst{n}("{nm}",H);')
        o.append(f'"RESULT {tag}: systems",cnt,"with solutions",bad,"seconds",(rtimer-st); quit;'); return '\n'.join(o)
def grow(J0, k, R, case, last=None):
    """growth by one at k: rows 1..R; rows 4, 5 only in case 1, with a = 1 for the rows before the last one (justified by the runs with last = 0); last = 0: coefficient a of the last row on its predecessor is 0"""
    N = 'ABCDE'; rows = [('A', k, (), {}, {}), ('B', k+1, ('A',), {'A': case}, {} if case else {'A': 1})]
    for i in range(2, R):
        es = tuple(N[:i]); fa, fb = ({x: 0 for x in es[:-1]}, {}) if case else ({}, {'A': 0})
        if i < R-1 or last is not None: fa[es[-1]] = 1 if i < R-1 else last
        rows.append((N[i], k+1, es, fa, fb))
    known = []                                    # all solutions of the run with 3 rows satisfy the first four, all solutions of the run with 4 rows the others (read off the logs; checked by check_logs.py)
    if R >= 4: known += ['kC', 'lC-XI', 'bCA', 'bCB-bBA-1']
    if R >= 5: known += ['kD', 'lD-XI', 'bDA', 'bDB', 'bDC-bBA-2']
    return Chain(J0, rows, 2, ['A'], known)
def consec(J0, k, steps, third, cases):
    """growth by one at k, k+1, ..., k+steps-1: rows of levels k, ..., k+steps, then `third` more rows of the last level"""
    N = 'ABCDEF'; rows = [('A', k, (), {}, {})] + [(N[i], k+i, (N[i-1],), {N[i-1]: cases[i-1]}, {} if cases[i-1] else {N[i-1]: 1}) for i in range(1, steps+1)]
    if third: e = (N[steps-1], N[steps]); rows.append((N[steps+1], k+steps, e, ({e[0]: 0} | ({e[1]: 1} if third == 2 else {})) if cases[-1] else {}, {} if cases[-1] else {e[0]: 0}))
    if third == 2: assert cases[-1]; e += (N[steps+1],); rows.append((N[steps+2], k+steps, e, {e[0]: 0, e[1]: 0}, {}))        # a = 1 in the third row: runs O6, N5 *_rows3_a0
    known = ['k%s' % N[steps+1], 'l%s-XI' % N[steps+1], 'b%s%s' % (N[steps+1], N[steps-1]), 'b%s%s-b%s%s-1' % (N[steps+1], N[steps], N[steps], N[steps-1])] if third == 2 else []       # as in grow, same k
    return Chain(J0, rows, steps+1, [N[i] for i in range(1, steps)], known)          # the zero rule of the first row is not needed
CASES = {}
for J0, k, R in ((1, 6, 4), (0, 5, 4), (1, 7, 5), (0, 6, 5)):
    t = 'NO'[J0] + str(k); CASES[f'{t}_case0_rows3'] = grow(J0, k, 3, 0)
    for r in range(3, R+1):
        CASES[f'{t}_case1_rows{r}'] = grow(J0, k, r, 1)
        if r < R: CASES[f'{t}_case1_rows{r}_a0'] = grow(J0, k, r, 1, 0)
for c in itertools.product((0, 1), repeat=2): CASES['Di_O_%d%d' % c] = consec(1, 5, 2, 1, c); CASES['Di_N_%d%d' % c] = consec(0, 4, 2, 1, c)
CASES['Di_O_01_rows5'] = consec(1, 5, 2, 2, (0, 1)); CASES['Di_O_11_rows5'] = consec(1, 5, 2, 2, (1, 1)); CASES['Di_N_01_rows5'] = consec(0, 4, 2, 2, (0, 1)); CASES['Di_N_11_rows5'] = consec(0, 4, 2, 2, (1, 1))
for c in itertools.product((0, 1), repeat=2): CASES['C4_O_%d%d' % c] = consec(1, 3, 2, 0, c)                # growth by one at k = 3, 4 (used in meet.py)
for c in itertools.product((0, 1), repeat=3): CASES['Dii_O_%d%d%d' % c] = consec(1, 3, 3, 1, c)
if __name__ == '__main__':
    os.makedirs(sys.argv[1], exist_ok=True)
    for n, c in CASES.items(): open(os.path.join(sys.argv[1], n + '.sing'), 'w').write(c.text(n))
    print(len(CASES), 'files')
