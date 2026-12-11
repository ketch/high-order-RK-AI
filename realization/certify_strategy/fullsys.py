"""Full Lemma-A system of a second part (Theorem E construction), its size and its rank at a numerical zero.

Experiment for STRATEGY.md, Section 5. For a stored second part (json of the searches in realization/moderate/explicit{9..13,32},
fields op, e, I, d, marks, x, stages = [order, node, functional]) the unknowns are
  d, the chain nodes x_1..x_I, and for every new stage its node y and its moments f(s), ..., f(s^o)
and the equations are the conditions of Lemma A (realization/nonlinear/build/NOTES.md) in the form used by all checks:
  a stage of order o with functional f and node y exists if f kills J U(o-1) and (s-y) U(o-1),
  U(j) = polynomials of degree <= j killed by all available rows of order >= j (E_0 included),
followed by the chain of Theorem E: psi_0 kills U(e), then psi_i J kills U(e) for i = 1..I (each chain row added after its test).
No word-specific reduction is used. The opening (15 stages and the row of order 9) is rebuilt with openings.py of
../moderate/explicit20to22 and the hidden parameters of build12.py (they do not change the spaces U(j), j >= 7).
Nothing here is certified: mpmath, central differences, rank by complete pivoting.

usage: python3 fullsys.py SECOND.json DPS STEP_EXP [jacobian [TOL_EXP]]
  without 'jacobian': counts only (one evaluation); with it: Jacobian by central differences and its rank, stage by stage.
"""
import sys, os, json, time
H = os.path.dirname(os.path.abspath(__file__)); M = os.path.join(H, '..', 'moderate')
sys.path[:0] = [os.path.join(M, 'explicit20to22'), os.path.join(M, 'explicit9')]
sys.dont_write_bytecode = True
from real import *            # mpmath, mpf, J, tx, app, fJ, rref, null
import openings as OP
from build12 import hidden

mp.mp.dps = int(sys.argv[2]); STEP = mpf(10)**(-int(sys.argv[3])); JAC = len(sys.argv) > 4 and sys.argv[4] == 'jacobian'
D = json.load(open(sys.argv[1])); e, I = D['e'], D['I']
O = json.load(open(os.path.join(M, 'explicit9', 'data', 'openings.json')))[D['op']-1]; par = OP.root(O['fam'], float(O['par']))
nodes = [float(t) for t in D['x']]+[float(s[1]) for s in D['stages']]+[(1-float(m))/float(D['d']) for m in D['marks']]+[1/float(D['d'])]
hid = hidden(O['fam'], par, 1, nodes)
S, W = OP.build15(O['fam'], par, hid, ('w', 'p', 'p', 'w'), False, False); OP.row9(S, W)
BASE = [(o, list(f)) for o, f, r in S.rows]                       # orders and functionals of the opening rows (E_0 has order 99)
ORD = [s[0] for s in D['stages']]

def pack():
    v = [mpf(D['d'])]+[mpf(t) for t in D['x']]
    for o, y, f in D['stages']:
        f = [mpf(t) for t in f]; sc = max(abs(t) for t in f); v += [mpf(y)]+[t/sc for t in f[1:o+1]]
    return v
def unpack(v):
    v = list(v); d = v[0]; xs = v[1:1+I]; k = 1+I; st = []
    for o in ORD: st.append((v[k], [mpf(0)]+v[k+1:k+1+o])); k += 1+o
    assert k == len(v); return d, xs, st
def psis(d, xs):
    """psi_I(p) = int_0^1 prod_marks (1-t-m) p(t/d) dt ... as second12 in build12.py; psi_(i-1) = psi_i((s-x_i) .)"""
    marks = [mpf(0)]+[mpf(x) for x in D['marks']]; w = [mpf(1)]; n = I+e+4
    def pmul(a, b): return OP.polymul(a, b)
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-xs[i-1], mpf(1)])
    return psi

PIV = {}                                                        # frozen choices: key -> (independent rows, pivot columns)
def kernel(rows, j, key):
    """basis of U(j) (coefficient lists of length j+1) with a choice of rows and pivots made once at the base point"""
    Mx = [f[:j+1]+[mpf(0)]*(j+1-len(f[:j+1])) for o, f in rows if o >= j]
    Mx = [[c/max(abs(t) for t in r) for c in r] if any(r) else r for r in Mx]      # scale each functional (the span is unchanged; rank decisions need it)
    if key not in PIV:
        T = [list(c) for c in zip(*Mx)]; _, rsel = rref(T); Mi = [Mx[i] for i in rsel]; _, pc = rref(Mi); PIV[key] = (rsel, pc)
    rsel, pc = PIV[key]; Mi = [Mx[i] for i in rsel]; A = mp.matrix([[r[c] for c in pc] for r in Mi]); out = []
    for c in range(j+1):
        if c in pc: continue
        x = mp.lu_solve(A, mp.matrix([-r[c] for r in Mi])); v = [mpf(0)]*(j+1); v[c] = mpf(1)
        for t, p in enumerate(pc): v[p] = x[t]
        out.append(v)
    return out

def system(v, info=None):
    d, xs, st = unpack(v); rows = list(BASE); eq = []
    for k, (o, (y, f)) in enumerate(zip(ORD, st)):
        U = kernel(rows, o-1, ('s', k))
        a = [app(f, J(p)) for p in U]; b = [app(f, tx(p, y)) for p in U]; eq += a+b
        if info is not None: info.append(('stage %d' % (k+1), o, len(U), len(kernel(rows, o-2, ('t', k))) if o >= 2 else 0, len(a)+len(b), y))
        rows.append((o, f))
    ps = psis(d, xs); U = kernel(rows, e, ('c', 0)); a = [app(ps[0], p) for p in U]; eq += a; rows.append((e, ps[0]))
    if info is not None: info.append(('chain 0', e, len(U), 0, len(a), mpf(0)))
    for i in range(1, I+1):
        U = kernel(rows, e, ('c', i)); a = [app(fJ(ps[i]), p) for p in U]; eq += a; rows.append((e+1, ps[i]))
        if info is not None: info.append(('chain %d' % i, e+1, len(U), 0, len(a), xs[i-1]))
    if info is not None: info.append(('U(e) after the chain', e, len(kernel(rows, e, ('end', 0))), 0, 0, mpf(0)))
    return eq

def rank_profile(Jm, blocks, tol_exp):
    """rows of Jm (list of lists) in blocks; Gram-Schmidt in this order (two passes); returns the norms of the new directions"""
    Q = []; out = []
    for b in blocks:
        res = []
        for r in b:
            w = list(r)
            for _ in range(2):
                for q in Q:
                    c = mp.fdot(w, q); w = [a-c*t for a, t in zip(w, q)]
            nr = mp.sqrt(mp.fdot(w, w)); res.append(nr)
            if nr > mpf(10)**(-tol_exp): Q.append([a/nr for a in w])
        out.append(res)
    return out

if __name__ == '__main__':
    t0 = time.time(); v = pack(); info = []; F = system(v, info); n = len(v)
    print("file", sys.argv[1], "order", D['K']+e+3, "e", e, "I", I, "new stages", len(ORD), "orders", ORD)
    print("unknowns", n, "(d, %d chain nodes, nodes and moments of the new stages)" % I, "equations", len(F), "max |residual| at the stored zero", mp.nstr(max(abs(t) for t in F), 3), "time of one evaluation %.1f s" % (time.time()-t0))
    gauge = 0; pred = 0
    for name, o, dU, dU2, neq, y in info:
        print("  %-22s order %2d dim U(o-1) %2d dim U(o-2) %2d equations %2d node %s" % (name, o, dU, dU2, neq, mp.nstr(y, 8)))
        if name.startswith('stage'): pred += dU2
    print("generic dependencies predicted by (s-y)Jf = J(sf) + J(Jf) - yJf, f in U(o-2) (sum of dim U(o-2)):", pred)
    # gauge: scale of each functional, and adding older rows of order >= o (o - dim U_before(o) on V_o)
    rows = list(BASE); _, _, st = unpack(v)
    for k, (o, (y, f)) in enumerate(zip(ORD, st)):
        gauge += 1+(o-len(kernel(rows, o, ('g', k)))); rows.append((o, f))
    print("gauge directions (scale, older rows):", gauge, "; unknowns minus gauge:", n-gauge)
    if JAC:
        t1 = time.time(); cols = []
        for i in range(n):
            vp = list(v); vm = list(v); hstep = STEP*max(1, abs(v[i])); vp[i] += hstep; vm[i] -= hstep
            Fp, Fm = system(vp), system(vm); cols.append([(a-b)/(2*hstep) for a, b in zip(Fp, Fm)])
            if i % 20 == 0: print("   column", i, "of", n, "%.0f s" % (time.time()-t1)); sys.stdout.flush()
        Jm = [[cols[i][r] for i in range(n)] for r in range(len(F))]
        Jm = [[c/mp.sqrt(mp.fdot(row, row)) for c in row] for row in Jm]          # unit rows: the equations have very different scales (psi ~ 1e-14)
        k = 0; blocks = []; names = []
        for name, o, dU, dU2, neq, y in info:
            if neq: blocks.append(Jm[k:k+neq]); names.append((name, neq, dU2)); k += neq
        tol = int(sys.argv[5]) if len(sys.argv) > 5 else int(sys.argv[3])*3//4
        prof = rank_profile(Jm, blocks, tol); rank = 0; deps = 0
        print("rank profile (new directions per block; threshold 1e-%d):" % tol)
        for (name, neq, dU2), res in zip(names, prof):
            new = sum(1 for t in res if t > mpf(10)**(-tol)); rank += new; deps += neq-new
            print("  %-12s equations %2d new %2d dependent %2d (dim U(o-2) %d) smallest new %s largest dropped %s" % (name, neq, new, neq-new, dU2,
                  mp.nstr(min([t for t in res if t > mpf(10)**(-tol)] or [mpf(0)]), 3), mp.nstr(max([t for t in res if t <= mpf(10)**(-tol)] or [mpf(0)]), 3)))
            if name.startswith('chain') or neq-new: print("      all norms:", [mp.nstr(t, 3) for t in sorted(res)])
        print("equations", len(F), "rank", rank, "dependent", deps, "unknowns", n, "gauge", gauge, "family dimension n - rank - gauge", n-rank-gauge, "time %.0f s" % (time.time()-t0))
