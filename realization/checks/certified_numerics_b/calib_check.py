"""calib_check.py (checker B): independent check of the calibration systems of
realization/certified_numerics/NOTES.md, Section 3 (kind B branch 1; kind A I alpha and II alpha).

Own code; nothing of certified_numerics/scripts is imported.  For a system file (format of calib/: 'vars:' line,
then 'name: polynomial' lines; names starting with 'extra' are not equations):

 (a) deg X in (P^1)^n, by the DIAGONAL HILBERT FUNCTION (a method different from the notes' charts):
     each equation F is homogenized in each unknown x_i separately with its own degree d_i(F) over Q;
     h(t) = dim (S/J)_(t,...,t) = #monomials of multidegree (t,..,t) - rank of the Macaulay matrix
     (rows: monomial * generator of multidegree (t,..,t)).  Computed over F_p (flint nmod_mat) and over Q
     (flint fmpz_mat).  For a finite scheme h(t) is eventually the degree (Segre embedding).
 (b) the same degree over Q AND modulo p by charts, with my own Singular input: in chart T every x_i, i in T,
     is replaced by 1/x_i (times x_i^d_i(F)); the multiplicity sitting on {x_i = 0, i in T} is computed as
     the dimension of the local algebra at that subspace: vdim(I_T) - vdim(I_T : <x_i, i in T>^inf)
     (Singular 'sat' only as a quotient-stabilization loop written here, see proc mysat).
 (c) exact solution over Q (Singular, characteristic 0): affine vdim, radical vdim, the eliminant in the last
     unknown, and the 'extra' exclusion conditions: ideal + extra = <1> over Q.
Usage: python calib_check.py SYSFILE PRIME TMAX SINGULAR"""
import sys, itertools, subprocess
import sympy as S
import flint

sysfile, P, TMAX, SING = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
lines = [l.strip() for l in open(sysfile) if l.strip() and not l.strip().startswith('#')]
vn = lines[0].split(':', 1)[1].split(); xs = S.symbols(vn); n = len(xs)
eqs, extras = [], []
for l in lines[1:]:
    nm, ex = l.split(':', 1)
    p = S.Poly(S.sympify(ex.strip().replace('^', '**')), *xs)
    (extras if nm.strip().startswith('extra') else eqs).append((nm.strip(), p))
print('system', sysfile, 'unknowns', vn, 'equations', [e[0] for e in eqs], 'extras', [e[0] for e in extras])
for nm, p in eqs:
    assert all(c == int(c) for c in p.coeffs()), 'non-integer coefficient'
    print('  %s: degrees in each unknown %s' % (nm, p.degree_list()))

# ---------- (a) diagonal Hilbert function ----------
def diag_h(t, modp):
    cols = list(itertools.product(range(t + 1), repeat=n))     # exponent of x_i (the homogenizer has t - e_i)
    ci = {c: i for i, c in enumerate(cols)}
    rows = []
    for nm, p in eqs:
        d = p.degree_list()
        if any(di > t for di in d):
            continue
        for mult in itertools.product(*[range(t - d[i] + 1) for i in range(n)]):
            row = {}
            for mon, c in p.terms():
                key = tuple(mon[i] + mult[i] for i in range(n))
                row[ci[key]] = int(c)
            rows.append(row)
    if not rows:
        return len(cols)
    if modp:
        M = flint.nmod_mat(len(rows), len(cols), P)
    else:
        M = flint.fmpz_mat(len(rows), len(cols))
    for r, row in enumerate(rows):
        for j, c in row.items():
            M[r, j] = c % P if modp else c
    return len(cols) - M.rank()
hp = [diag_h(t, True) for t in range(1, TMAX + 1)]
print('(a) diagonal Hilbert function mod %d, t = 1..%d:' % (P, TMAX), hp)
hq = [diag_h(t, False) for t in range(1, TMAX + 1)]
print('(a) diagonal Hilbert function over Q,    t = 1..%d:' % TMAX, hq)
print('    Lemma 1 (multigraded) h_Q(t) <= h_p(t) for all t:', all(a <= b for a, b in zip(hq, hp)))

# ---------- (b), (c) Singular ----------
def fmt(terms):
    s = []
    for mon, c in terms:
        t = str(int(c))
        for v, e in zip(vn, mon):
            if e:
                t += '*%s^%d' % (v, e)
        s.append(t)
    r = '+'.join(s).replace('+-', '-') if s else '0'
    assert '(' not in r and '/' not in r
    return r
def chart_gens(T):
    out = []
    for nm, p in eqs:
        d = p.degree_list()
        out.append(fmt([(tuple((d[i] - mon[i]) if i in T else mon[i] for i in range(n)), c) for mon, c in p.terms()]))
    return out
def sing_charts(ch):
    L = ['option(redSB);', 'ring r=%s,(%s),dp;' % (ch, ','.join(vn)),
         'proc mysat(ideal J, ideal f) { ideal I=std(J); ideal K; while(1){K=std(quotient(I,f)); if(size(reduce(K,I,1))==0){return(I);} I=K;} }',
         'int tot=0; int fin=1; int va, vb; ideal I, G, Sa;']
    for k in range(n + 1):
        for T in itertools.combinations(range(n), k):
            Tn = '[' + ','.join(vn[i] for i in T) + ']'
            L.append('I=%s; G=std(I);' % ','.join(chart_gens(T)))
            L.append('if (dim(G)>0) { "chart %s: positive dimension"; fin=0; }' % Tn)
            if T:
                L.append('else { va=vdim(G); if (dim(G)<0) {va=0;} Sa=mysat(G, ideal(%s)); vb=vdim(Sa); if (dim(Sa)<0) {vb=0;} '
                         '"chart %s (these unknowns at infinity): multiplicity", va-vb; tot=tot+va-vb; }' % (','.join(vn[i] for i in T), Tn))
            else:
                L.append('else { va=vdim(G); if (dim(G)<0) {va=0;} "affine chart: vdim", va; tot=tot+va; }')
    L.append('if (fin) { "char %s: finite in (P^1)^%d, degree", tot; } else { "char %s: NOT finite"; }' % (ch, n, ch))
    return L
def sing_exact():
    L = ['option(redSB);', 'LIB "primdec.lib";', 'ring r=0,(%s),dp;' % ','.join(vn),
         'ideal I=%s; ideal G=std(I);' % ','.join(fmt(p.terms()) for _, p in eqs),
         '"over Q: affine dim", dim(G), "vdim", vdim(G), "radical vdim", vdim(std(radical(G)));',
         'ring rl=0,(%s),lp; ideal G=std(imap(r,G)); "univariate eliminant in %s:"; G[1]; "lex basis size", size(G); setring r;' % (','.join(vn), vn[-1])]
    for nm, p in extras:
        L.append('"%s: ideal + it over Q =", std(G+ideal(%s));' % (nm, fmt(p.terms())))
    return L
def sing_local():
    # exact local multiplicity over Q at the ORIGIN of every chart T != {} (the point with exactly the unknowns
    # of T at infinity and the others 0), local ordering ds: vdim of the local standard basis (0 if not a zero)
    L = ['ring rloc=0,(%s),ds;' % ','.join(vn), 'ideal IL; int vl;']
    for k in range(1, n + 1):
        for T in itertools.combinations(range(n), k):
            L.append('IL=std(ideal(%s)); vl=vdim(IL); if (dim(IL)<0) {vl=0;} "local multiplicity over Q at the origin of chart [%s]:", vl;'
                     % (','.join(chart_gens(T)), ','.join(vn[i] for i in T)))
    return L
script = sing_charts(0) + sing_charts(P) + sing_exact() + sing_local() + ['"DONE";', 'quit;']
fn = sysfile.split('/')[-1] + '.check.sing'
open(fn, 'w').write('\n'.join(script) + '\n')
res = subprocess.run([SING, '-q', fn], capture_output=True, text=True, timeout=600)
print(res.stdout); print(res.stderr)
