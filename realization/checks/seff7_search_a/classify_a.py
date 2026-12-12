"""Checker A (seff7_search): own classification of refinement outputs (.refout of refine_b.jl, .crefout of ceref.jl).
Criterion (stricter than the author's classify.py, which uses only "last residual < 1e-60"):
  genuine  = last residual < 1e-60 AND a quadratic phase is seen (one of the last three steps has log10 r_k <= 1.5 log10 r_{k-1}, r_{k-1} < 1e-10)
             AND (real case) the refined tableau written by refine_b.jl (.ref file) has an independent mpmath residual
             (fo_check.residual, own composition) < 1e-55 and max|A,b| < 1e4 (genuine ones with two equal nodes,
             gap < 1e-8, are counted and listed: they are RK methods with a repeated node)
             AND (complex case) the printed nodes (3 decimals) are pairwise distinct (else marked 'gap unresolved').
  slow     = last residual < 1e-15 but not genuine;  other = the rest.
Also counts 'any' = last residual < 1e-60 (the author's criterion).
Usage: python3 classify_a.py RUNDIR K1 K2 ... (real)    or    python3 classify_a.py --cplx FILE.crefout ..."""
import sys, os, math, glob
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fo_check as fo


def hist_of(l):
    return [float(x) for x in l.split('history')[1].split('|')[0].split()]


def superlinear(h):
    """quadratic phase seen: some step among the last three with r_{k-1} < 1e-10 and log10 r_k <= 1.5 log10 r_{k-1}
    (the last step alone can fall short of 1.5 when it hits the 256-bit precision floor near 1e-75)"""
    if len(h) == 1:
        return h[0] < 1e-60
    for k in range(max(1, len(h) - 3), len(h)):
        if h[k - 1] < 1e-10 and h[k] > 0 and math.log10(h[k]) <= 1.5 * math.log10(h[k - 1]):
            return True
    return False


def read_ref(fn):
    A, b, beta, s = {}, {}, {}, 0
    for l in open(fn):
        w = l.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = mp.mpf(w[3]); s = max(s, int(w[1]))
        elif w[0] == 'b':
            b[int(w[1])] = mp.mpf(w[2]); s = max(s, int(w[1]))
        elif w[0] == 'beta':
            beta[fo.parse_bracket(w[1])] = mp.mpf(w[2])
    Am = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    return Am, [b[i + 1] for i in range(s)], beta


def main():
    mp.mp.dps = 90
    by = fo.trees_upto(7)
    T7 = [t for m in range(1, 8) for t in by[m]]
    C = {t: fo.cuts(t) for t in T7}
    if sys.argv[1] == '--cplx':
        tot = [0, 0, 0, 0, 0]
        for fn in sys.argv[2:]:
            g = sl = ot = anyg = unres = 0
            for l in open(fn):
                if not l.startswith('line'):
                    continue
                h = hist_of(l)
                last = h[-1]
                cs = l.split(' c = ')[1].split()
                cv = [complex(x.replace('i', 'j')) for x in cs]
                gap = min(abs(cv[i] - cv[j]) for i in range(len(cv)) for j in range(i))
                imab = float(l.split('max|Im A,b|')[1].split()[0])
                anyg += last < 1e-60
                if last < 1e-60 and superlinear(h):
                    g += 1
                    if gap < 0.0015:
                        unres += 1
                elif last < 1e-15:
                    sl += 1
                else:
                    ot += 1
            print('%-24s any(<1e-60) %3d  genuine %3d (of which printed-node gap unresolved %d)  slow %3d  other %3d' % (
                os.path.basename(fn), anyg, g, unres, sl, ot))
            tot = [tot[0] + anyg, tot[1] + g, tot[2] + unres, tot[3] + sl, tot[4] + ot]
        print('total any %d genuine %d (gap unresolved %d) slow %d other %d' % tuple(tot))
        return
    rd = sys.argv[1]
    for run in sys.argv[2:]:
        fn = os.path.join(rd, run + '.sol.refout')
        g = sl = ot = anyg = 0
        gaps, mabs, ress, d1s, rep = [], [], [], [], []
        for l in open(fn):
            if not l.startswith('line'):
                continue
            li = int(l.split()[1].rstrip(':'))
            h = hist_of(l)
            last = h[-1]
            anyg += last < 1e-60
            ok = last < 1e-60 and superlinear(h)
            if ok:
                ref = os.path.join(rd, '%s.sol.line%d.ref' % (run, li))
                Am, bm, beta = read_ref(ref)
                s = len(bm)
                R = fo.residual(Am, bm, beta, T7, C, one=mp.mpf(1))
                res = max(abs(R[t]) for t in T7)
                c = [sum(r) for r in Am]
                gap = min(abs(c[i] - c[j]) for i in range(s) for j in range(i))
                mab = max([abs(x) for r in Am for x in r] + [abs(x) for x in bm])
                d1 = max(abs(sum(bm[i] * (Am[i][j] + (c[j] - 1) * (i == j)) for i in range(s))) for j in range(s))
                ok = res < mp.mpf('1e-55') and mab < 1e4
                if ok and gap < 1e-8:
                    rep.append('line%d: node gap %s' % (li, mp.nstr(gap, 3)))
                if ok:
                    gaps.append(float(gap)); mabs.append(float(mab)); ress.append(float(res)); d1s.append(float(d1))
            if ok:
                g += 1
            elif last < 1e-15:
                sl += 1
            else:
                ot += 1
        extra = ''
        if gaps:
            extra = ' | genuine: own residual <= %.1e, gap %.1e..%.1e, max|A,b| %.1f..%.1f, D(1) defect max %.1e' % (
                max(ress), min(gaps), max(gaps), min(mabs), max(mabs), max(d1s))
        print('%-5s any(<1e-60) %3d  genuine %3d  slow %3d  other %3d%s%s' % (run, anyg, g, sl, ot, extra, ('  REPEATED NODE: ' + '; '.join(rep)) if rep else ''))


main()
