"""Checker A of realization/certify_strategy/STRATEGY.md, Section 5: independent controls on fullsys.py's rank profile.

usage: python3 -B check_a.py CERTIFY_STRATEGY_DIR SECOND.json DPS STEP_EXP TOL_EXP [svd]

Uses fullsys.py's system() (the equations themselves are what is being checked, so they are reused), and adds:
 1. frozen pivots: for every kernel() call at the base point, the number of rows of order >= j, the number kept (rsel),
    and the largest value of an excluded row on the computed basis of U(j) (0 means the excluded rows are dependent at the zero);
 2. Lemma D inclusions at the zero: for g in U(o-2), the largest value of all rows of order >= o-1 on s*g and J g;
 3. the Jacobian by central differences at DPS / step 10^-STEP_EXP (own loop), unit rows, then
    (a) fullsys.rank_profile (block Gram-Schmidt) and (b) if 'svd': all singular values of the unit-row Jacobian (mpmath svd_r),
    which do not depend on the order of the rows; and (c) the norm of each Lemma-D combination of Jacobian rows.
Nothing here is certified.
"""
import sys, os, time
CS, JS, DPS, SE, TE = sys.argv[1:6]; SVD = len(sys.argv) > 6 and sys.argv[6] == 'svd'
sys.argv = ['fullsys.py', JS, DPS, SE]
sys.path.insert(0, os.path.abspath(CS))
import fullsys as F
mp, mpf = F.mp, F.mpf
t0 = time.time(); v = F.pack(); n = len(v)

# 1. frozen pivots
REC = {}
orig = F.kernel
def kern(rows, j, key):
    first = key not in F.PIV; out = orig(rows, j, key)
    if first:
        rs = [f[:j+1]+[mpf(0)]*(j+1-len(f[:j+1])) for o, f in rows if o >= j]
        rs = [[c/max(abs(t) for t in r) for c in r] for r in rs]
        rsel = F.PIV[key][0]; exc = [i for i in range(len(rs)) if i not in rsel]
        worst = max([abs(F.app(rs[i], p)) for i in exc for p in out] or [mpf(0)])
        REC[key] = (j, len(rs), len(rsel), len(out), worst)
    return out
F.kernel = kern
info = []; Fv = F.system(v, info)
print("file", JS, "dps", DPS, "unknowns", n, "equations", len(Fv), "max|residual|", mp.nstr(max(abs(t) for t in Fv), 3))
print("1. kernel calls with excluded rows (key, j, rows of order >= j, kept, dim U(j), largest |excluded row on U(j)|):")
nexc = 0
for key, (j, nr, ns, du, w) in REC.items():
    if nr > ns: nexc += 1; print("   ", key, j, nr, ns, du, mp.nstr(w, 3), "forced by count" if nr > j+1 else "NOT forced by count (j+1 = %d)" % (j+1))
print("   kernel calls:", len(REC), "with excluded rows:", nexc)

# 2. Lemma D inclusions at the zero
d, xs, st = F.unpack(v); rows = list(F.BASE); worst = mpf(0)
for k, (o, (y, f)) in enumerate(zip(F.ORD, st)):
    if o >= 2:
        U2 = orig(rows, o-2, ('chk2', k))
        for g in U2:
            for h in (F.tx(g, 0), F.J(g)):
                for oo, ff in rows:
                    if oo >= o-1:
                        nf = max(abs(t) for t in ff[:o]); val = abs(F.app(ff[:o], h+[mpf(0)]*(o-len(h))))/nf; worst = max(worst, val)
    rows.append((o, f))
print("2. Lemma D inclusions s U(o-2), J U(o-2) in U(o-1) at the zero: largest |row/max|row| on s g, J g| =", mp.nstr(worst, 3))
sys.stdout.flush()

# 3. Jacobian
STEP = mpf(10)**(-int(SE)); t1 = time.time(); cols = []
for i in range(n):
    vp = list(v); vm = list(v); h = STEP*max(1, abs(v[i])); vp[i] += h; vm[i] -= h
    a, b = F.system(vp), F.system(vm); cols.append([(x-y)/(2*h) for x, y in zip(a, b)])
    if i % 50 == 0: print("   column", i, "of", n, "%.0f s" % (time.time()-t1)); sys.stdout.flush()
Jm = [[cols[i][r] for i in range(n)] for r in range(len(Fv))]
Jm = [[c/mp.sqrt(mp.fdot(row, row)) for c in row] for row in Jm]
k = 0; blocks = []; names = []
for name, o, dU, dU2, neq, y in info:
    if neq: blocks.append((name, k, neq, dU, dU2)); k += neq
tol = int(TE); prof = F.rank_profile(Jm, [Jm[k:k+m] for _, k, m, _, _ in blocks], tol)
rank = 0
print("3a. block Gram-Schmidt, threshold 1e-%d: per block (equations, new, dim U(o-2), smallest kept, largest dropped)" % tol)
for (name, k, m, dU, dU2), res in zip(blocks, prof):
    kept = [t for t in res if t > mpf(10)**(-tol)]; dr = [t for t in res if t <= mpf(10)**(-tol)]; rank += len(kept)
    flag = "" if m-len(kept) == dU2 else "   <-- differs from Lemma D"
    print("   %-9s %2d %2d %d %s %s%s" % (name, m, len(kept), dU2, mp.nstr(min(kept or [mpf(0)]), 3), mp.nstr(max(dr or [mpf(0)]), 3), flag))
    if name.startswith('chain'): print("       chain norms:", [mp.nstr(t, 3) for t in sorted(res)])
print("   rank", rank, "of", len(Fv))
# 3c. Lemma D combinations: in each stage block, rows b_k = f((s-y)p_k) (p_k basis of U(o-1)); for g in U(o-2), Jg = sum alpha_k p_k.
#     At first order sum alpha_k b_k should lie in the span of all earlier rows (earlier blocks: the inclusions s g, J g in U(o-1)
#     use their equations) and the a-rows f(J p_k) of the block. We print the relative residual of that projection.
print("3c. Lemma D combinations: |sum alpha_k b_k - projection on (earlier rows + a-rows of the block)| / |sum alpha_k b_k|")
rawJ = [[cols[i][r] for i in range(n)] for r in range(len(Fv))]
rows = list(F.BASE); worst = mpf(0); Q = []
def addq(r):
    w = list(r)
    for _ in range(2):
        for q in Q: c = mp.fdot(w, q); w = [x-c*t for x, t in zip(w, q)]
    nr = mp.sqrt(mp.fdot(w, w))
    if nr > mpf(10)**(-tol): Q.append([x/nr for x in w])
def resid(r):
    w = list(r); n0 = mp.sqrt(mp.fdot(w, w))
    for _ in range(2):
        for q in Q: c = mp.fdot(w, q); w = [x-c*t for x, t in zip(w, q)]
    return n0, mp.sqrt(mp.fdot(w, w))/n0
assert [b[0] for b in blocks[:len(F.ORD)]] == ['stage %d' % (i+1) for i in range(len(F.ORD))]
for bi, (name, k, m, dU, dU2) in enumerate(blocks):
    if not name.startswith('stage'):
        for r in Jm[k:k+m]: addq(r)
        continue
    o, (y, f) = F.ORD[bi], st[bi]
    for r in Jm[k:k+dU]: addq(r)
    if dU2:
        U1 = orig(rows, o-1, ('s', bi)); U2 = orig(rows, o-2, ('chk2', bi)); B = rawJ[k+dU:k+2*dU]
        Pm = mp.matrix([p+[mpf(0)]*(o-len(p)) for p in U1]).T
        for g in U2:
            Jg = F.J(g); Jg = Jg+[mpf(0)]*(o-len(Jg))
            al = mp.lu_solve(Pm.T*Pm, Pm.T*mp.matrix(Jg[:o]))
            fit = mp.norm(Pm*al-mp.matrix(Jg[:o]))
            comb = [mp.fsum(al[t]*B[t][c] for t in range(dU)) for c in range(n)]
            nc, r = resid(comb); worst = max(worst, r)
            print("   %-9s J g in span U(o-1): residual %s; |comb| %s; relative residual after projection %s" % (name, mp.nstr(fit, 3), mp.nstr(nc, 3), mp.nstr(r, 3)))
    for r in Jm[k+dU:k+m]: addq(r)
    rows.append((o, f))
print("   largest relative residual", mp.nstr(worst, 3))
sys.stdout.flush()
if SVD:
    t2 = time.time(); S = mp.svd_r(mp.matrix(Jm), compute_uv=False); sv = sorted([S[i] for i in range(len(S))])
    print("3b. singular values of the unit-row Jacobian (%d), smallest 30:" % len(sv), [mp.nstr(t, 3) for t in sv[:30]])
    gaps = [(sv[i+1]/sv[i] if sv[i] > 0 else mpf('inf'), i) for i in range(len(sv)-1)]
    g, i = max(gaps[:40]); print("   largest ratio among the 40 smallest: sigma_%d / sigma_%d = %s; below the gap: %d, numerical rank %d (%.0f s)" % (i+2, i+1, mp.nstr(g, 3), i+1, len(sv)-(i+1), time.time()-t2))
print("total time %.0f s" % (time.time()-t0))
