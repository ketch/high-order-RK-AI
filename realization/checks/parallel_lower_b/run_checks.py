"""Tests of Lemmas 1-3 and Corollary 3a of realization/parallel/lower/NOTES.md on rational tableaux (exact over Q).
Usage: python3 run_checks.py  (prints a log; about 30 s on the laptop)."""
import sys, random
from fractions import Fraction as Fr
from plow import *

F = Field(exact=True)
SLACK = []  # first new-pivot step minus (2k+2-g) in Corollary 3a tests

def wrap_schedule_gragg(stages, seq, p):
    """McNaughton-type pairing for midpoint extrapolation: chains of lengths n-1 (n = 2,4,..,p); pair the chain of
    length L with the chain of length p-2-L, run the longer one first and the shorter one right after it."""
    L = {j: n - 1 for j, n in enumerate(seq)}
    js = sorted(L, key=lambda j: L[j])
    start = {}
    used = set()
    # longest chain alone
    for j in js:
        start[j] = 1
    # pair the shortest unpaired with the one whose length sums to p-2
    lengths = {L[j]: j for j in js}
    for j in js:
        if j in used: continue
        partner = lengths.get(p - 2 - L[j])
        if partner is not None and partner != j and partner not in used:
            longer, shorter = (j, partner) if L[j] >= L[partner] else (partner, j)
            start[longer] = 1
            start[shorter] = 1 + L[longer]
            used.add(j); used.add(partner)
    g = []
    for (j, i) in stages:
        g.append(0 if j is None else start[j] + i - 1)
    return g

def widths(g, D):
    return [sum(1 for x in g if x == l) for l in range(D)]

def poly_order(P):
    for d, a in enumerate(P):
        if a != 0:
            return d
    return None

def check_all(name, A, b, g, p, D, log, kmax=None, rowtest=True):
    dep = deps(A, F)
    assert check_schedule(dep, g), name
    Delta = D - p
    q = p // 2
    kmax = q if kmax is None else kmax
    prof = column_profiles(A, b, g, D, kmax, F)
    nviol = {'L1': 0, 'L1poly0': 0, 'L2': 0, 'L3incl': 0, 'L3strict': 0, 'C3a_orig': 0, 'C3a_corr': 0}
    ntest = {kk: 0 for kk in nviol}
    d = {k: prof[k]['dimX'][0] - (k + 1) for k in range(kmax + 1)}
    log.append(f"{name}: s={len(A)}, p={p}, D={D}, widths={widths(g, D)}, d_k(k=1..{kmax})={[d[k] for k in range(1, kmax+1)]}")
    # Lemma 1
    for k in range(1, kmax + 1):
        if 2 * k > p: continue
        for j in range(1, D + 1):
            bound = max(0, min(k, 2 * k + Delta - j))
            ntest['L1'] += 1
            if gk(prof, k, j) > bound:
                nviol['L1'] += 1
                log.append(f"  L1 VIOLATION k={k} j={j} g={gk(prof,k,j)} bound={bound}")
            for P in prof[k]['Abasis'][j]:
                ntest['L1poly0'] += 1
                if not F.iszero(P[0]):
                    nviol['L1poly0'] += 1
    # Lemma 3 on every quiet window, and Corollary 3a
    for k in range(0, kmax + 1):
        if 2 * (k + 2) > p or k + 2 > kmax: continue
        for j in range(1, D):
            for jp in range(j + 1, D + 1):
                quiet = all(pivE(prof, k, l) == pivE(prof, k + 2, l) and pivF(prof, k, l) == pivF(prof, k + 2, l)
                            for l in range(j, jp))
                if not quiet: continue
                Uk = prof[k]['Abasis'][j]
                V = prof[k + 2]['Abasis'][jp]
                J2U = [pJ(pJ(P[:k + 1])) for P in Uk]
                J2U = [to_field(pad(P, kmax + 1), F) for P in J2U]
                rV = rank(V, F) if V else 0
                ntest['L3incl'] += 1
                if J2U and rank(V + J2U, F) != rV:
                    nviol['L3incl'] += 1
                    log.append(f"  L3 inclusion VIOLATION k={k} window=[{j},{jp})")
                rU = rank(Uk, F) if Uk else 0
                assert rU == gk(prof, k, j)
                assert rV == gk(prof, k + 2, jp)
                if rU > 0:
                    ntest['L3strict'] += 1
                    if rV <= rU:
                        nviol['L3strict'] += 1
                        log.append(f"  L3 strictness VIOLATION k={k} window=[{j},{jp}) dims {rU} {rV}")
        if Delta == 0:
            for j in range(1, D):
                gg = gk(prof, k, j)
                if gg == 0: continue
                newpiv = [l for l in range(j, D) if pivE(prof, k, l) != pivE(prof, k + 2, l) or pivF(prof, k, l) != pivF(prof, k + 2, l)]
                first = newpiv[0] if newpiv else None
                SLACK.append((first - (2 * k + 2 - gg)) if first is not None else None)
                for key, hi in (('C3a_orig', max(j, 2 * k + 2 - gg)), ('C3a_corr', 2 * k + 3 - gg)):
                    ntest[key] += 1
                    if first is None or first > hi:
                        nviol[key] += 1
                        if key == 'C3a_orig':
                            log.append(f"  Cor3a as stated fails: k={k} j={j} g={gg}: first new pivot at step {first}, stated range [{j},{hi}]")
    # Lemma 2 with X = E_l, Y = hatF_k, l + k <= p-1, 2k <= p-1 (unique row polynomials not needed for the lemma)
    if rowtest:
        rprof = row_profiles(A, b, g, D, min(kmax, p - 1), F)
        n = widths(g, D)
        for l in range(0, kmax + 1):
            for k in range(0, p - l):
                if k not in rprof: continue
                for st in range(D):
                    pX = pivE(prof, l, st)
                    # last pivots of hatF_k at st: dim(hatF cap R_<=st) - dim(hatF cap R_<=st-1)
                    pY = rprof[k]['dimR'][st] - rprof[k]['dimR'][st - 1]
                    ntest['L2'] += 1
                    if pX + pY > n[st]:
                        nviol['L2'] += 1
                        log.append(f"  L2 VIOLATION l={l} k={k} step={st}: {pX}+{pY} > {n[st]}")
    log.append("  tests/violations: " + ", ".join(f"{kk} {ntest[kk]}/{nviol[kk]}" for kk in nviol))
    return prof, nviol

def gtable(prof, k, D):
    return [gk(prof, k, j) for j in range(1, D + 1)]

def main():
    log = []
    rng = random.Random(20261211)
    tot = {}
    def acc(nv):
        for kk, v in nv.items():
            tot[kk] = tot.get(kk, 0) + v
    # 1. midpoint extrapolation p = 8, 12 (and 16 if asked), wrap-around schedule and level schedule
    plist = [8, 12] + ([16] if '16' in sys.argv else [])
    for p in plist:
        seq = list(range(2, p + 1, 2))
        A, b, stages = gragg(seq)
        # classical/linear order check: b w 1 = <Q_w> for |w| <= p-1, fails at p
        wd = word_data(A, b, p, F)
        ok = all(sum(bi * vi for bi, vi in zip(b, v)) == sum(Fr(a, d + 1) for d, a in enumerate(P))
                 for L in range(p) for v, P in wd[L])
        bad = sum(1 for v, P in wd[p] if sum(bi * vi for bi, vi in zip(b, v)) != sum(Fr(a, d + 1) for d, a in enumerate(P)))
        log.append(f"midpoint extrapolation p={p}: {len(A)} stages; caterpillar conditions |w|<=p-1 hold: {ok}; |w|=p violated: {bad} of {len(wd[p])}")
        dep = deps(A, F)
        lev = levels(dep)
        log.append(f"  depth (longest chain) = {max(lev)+1}")
        g = wrap_schedule_gragg(stages, seq, p)
        prof, nv = check_all(f"midpoint p={p} wrap", A, b, g, p, p, log)
        acc(nv)
        for k in range(1, p // 2 + 1):
            log.append(f"    g_{k}(j), j=1..{p}: {gtable(prof, k, p)}")
            maxstepE = max(l for l in range(p) if pivE(prof, k, l) > 0)
            log.append(f"      last step with a pivot of E_{k}: {maxstepE}")
        prof, nv = check_all(f"midpoint p={p} levels", A, b, lev, p, p, log)
        acc(nv)
        for t in range(3):
            gr = random_schedule(dep, p, rng)
            _, nv = check_all(f"midpoint p={p} random schedule {t}", A, b, gr, p, p, log)
            acc(nv)
        for Dx in (p + 1, p + 3):
            gr = random_schedule(dep, Dx, rng)
            _, nv = check_all(f"midpoint p={p} random schedule in D={Dx}", A, b, gr, p, Dx, log)
            acc(nv)
    # 2. other rational tableaux: Euler extrapolation (orders 4..8), midpoint with other sequences (depth > p)
    for p in (4, 5, 6, 7, 8):
        A, b, stages = euler(list(range(1, p + 1)))
        dep = deps(A, F)
        lev = levels(dep)
        _, nv = check_all(f"Euler extrap p={p} levels", A, b, lev, p, max(lev) + 1, log); acc(nv)
        for t in range(2):
            gr = random_schedule(dep, p + t, rng)
            _, nv = check_all(f"Euler extrap p={p} random D={p+t}", A, b, gr, p, p + t, log); acc(nv)
    for seq in ([2, 4, 6, 10], [2, 6, 8, 10], [4, 6, 8, 10], [2, 4, 8, 12]):
        A, b, stages = gragg(seq)
        p = 2 * len(seq)
        dep = deps(A, F)
        lev = levels(dep)
        D = max(lev) + 1
        _, nv = check_all(f"midpoint seq={seq} levels", A, b, lev, p, D, log); acc(nv)
        gr = random_schedule(dep, D + 1, rng)
        _, nv = check_all(f"midpoint seq={seq} random D={D+1}", A, b, gr, p, D + 1, log); acc(nv)
    # 3. positive control: pretend a larger order (Lemma 1 must then report violations)
    A, b, stages = gragg([2, 4, 6, 8])
    g = wrap_schedule_gragg(stages, [2, 4, 6, 8], 8)
    sub = []
    prof = column_profiles(A, b, g, 8, 4, F)
    viol = 0
    for k in range(1, 5):
        for j in range(1, 9):
            # Lemma 1 bound with p replaced by p+2 and D = p (Delta = -2 would be needed; use the D=p+2 bound with Delta=-2)
            if gk(prof, k, j) > max(0, min(k, 2 * k - 2 - j)):
                viol += 1
    log.append(f"positive control (Lemma 1 bound for a wrongly assumed order 10 at depth 8): {viol} violations reported")
    log.append("TOTAL violations: " + str(tot))
    print("\n".join(log))

if __name__ == '__main__':
    main()
