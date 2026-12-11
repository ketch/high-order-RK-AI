"""recipes2.py: recipes.py extended to orders 33-42 (NOTES Section 9). Changes: seeds of orders 18-32 (profiles from
seedprof.py, file seeds.json: name -> [q, M, v, [new profiles at h^v, h^(v+1), ...]]); conditions per row of order H for
ALL H (assumption [H], derived only for H <= 2v+1 in count5): number of products of two or three profiles whose degrees add
up to at most H (pairs from H = 2v, triples from H = 3v); rows of order above the last computed profile degree + v are
forbidden; K up to KMAX, e up to EMAX.
Enumeration of two-part construction recipes for explicit RK methods [H].

Model (as in ../moderate/explicit5/count5.py, explicit8/count13.py, explicit17to21/count2.py, explicit14/count14.py):
  order p = K + e + 3, total = X1(K) + K + R0(e), chain length I = K - w1 (w1 = marks of the first part).
First part: seed of order q >= K+1 (M stages + endpoint), free stages by levels, then w1 marks; count5 rules.
  Proved constraints: w1 <= (K-2)/2 (E3), w1 <= K - q/2 (E5 Sec. 4). Surplus (quadratic conditions subtracted) >= 0 [H].
Second part: an opening, free stages by levels, top stages, chain of I stages; count13 rules.
  Proved constraints: e <= K+1 (Theorem E), w2 <= I-1 (E6 Sec. 3), w2 <= (K+1)/2 (E13 Sec. 3). Visible surplus >= 0 [H].
Known exclusions applied: openings15 prefix 8,9,9,10,10 (E8 Sec. 3 [N]); I alpha prefixes 7,8,8,8 and 7,8,8,9 (E20 Sec. 2 [X]);
  no triple after a seed (E8 Sec. 7, E11 Sec. 2) -> seed openings use count5 rules (no triples).
python3 recipes.py [pmin pmax [slack]]"""
import sys, json, time, os

# name, q, M, v, a, b, where the profile numbers come from
SEEDS = [("s11_p8", 8, 11, 5, 1, 1, "v from E20b Sec. 3; a, b assumed"),
         ("s13_p9", 9, 13, 4, 1, 1, "prof.py on s13_p9_hpproj_khashin_j1 [N]"),
         ("s15_p10", 10, 15, 5, 1, 0, "count5"),
         ("s17_p11", 11, 17, 5, 1, 1, "assumed in count6"),
         ("s19_p12", 12, 19, 5, 1, 1, "count5"),
         ("s22_p13", 13, 22, 5, 1, 1, "count5"),
         ("s25_p14", 14, 25, 6, 2, 0, "count5"),
         ("s28_p15", 15, 28, 7, 2, 1, "count5"),
         ("s31_p16", 16, 31, 7, 2, 1, "count5"),
         ("s32_p16", 16, 32, 7, 1, 3, "count14"),
         ("s35_p17", 17, 35, 7, 1, 1, "count14"),
         ("s36_p17", 17, 36, 8, 2, 2, "count14")]
# first parts that were built (K: list of (X1, w1, name)) [N]
BUILT1 = {7: [(16, 2, "explicit2/3 K=7")], 8: [(19, 3, "Stepanov seed / E20b Moenius seed")], 9: [(23, 3, "Zhang K=9")],
          10: [(26, 4, "k10_B1/B2")], 11: [(31, 4, "k11_C1")], 12: [(37, 5, "k12_A1/B1"), (37, 4, "k12_W4a4")],
          13: [(42, 5, "k13_A1")], 14: [(48, 6, "k14_E1")], 15: [(58, 6, "k15_S1 (seed s36_p17)")]}
# second parts that were built: (opening, e, R0, w2, l2) -> name
BUILT2 = {("Ialpha", 8, 17, 4, 0): "E17 (orders 18,19,21)", ("Ialpha", 9, 21, 4, 0): "E17 (orders 20,22)",
          ("open15", 9, 20, 4, 0): "E20 (orders 20-22)", ("open15", 10, 24, 5, 0): "E9 (order 23)",
          ("open15", 10, 25, 5, 0): "E6 (order 23, 61)", ("open15", 11, 29, 5, 0): "word t (orders 24,25)",
          ("open15", 12, 34, 6, 0): "word Tt (26,27)", ("open15", 13, 39, 7, 0): "word TEt (29)",
          ("open15", 13, 39, 6, 0): "word TEp (28)", ("open15", 13, 40, 6, 0): "word TTt (29, 95)",
          ("open15", 14, 45, 7, 0): "word TEPt (30-32)"}
KMAX = int(os.environ.get("KMAX", "20")); EMAX = int(os.environ.get("EMAX", "21")); NEXTRA = int(os.environ.get("NEXTRA", "48")); QMAXD = int(os.environ.get("QMAXD", "5"))
RECORD = dict(zip(range(17, 33), (35, 39, 43, 47, 52, 56, 60, 65, 71, 76, 83, 88, 94, 100, 107, 118)))

import os
PROF = json.load(open(os.environ.get("SEEDS", "seeds.json")))
SEEDS2 = [(nm, q, M, v, prof) for nm, (q, M, v, prof) in PROF.items()]
def conds(H, v, prof):
    """conditions for a row of order H from profiles of degrees v, v+1, ... (counts prof): products of 2 or 3 profiles"""
    D = [v+i for i in range(len(prof))]
    if H > D[-1]+v: return 999
    n = 0
    for i in range(len(D)):
        for j in range(i, len(D)):
            if D[i]+D[j] <= H: n += prof[i]*prof[j] if i < j else prof[i]*(prof[i]+1)//2
            for k in range(j, len(D)):
                if D[i]+D[j]+D[k] <= H:
                    a, b, c = prof[i], prof[j], prof[k]
                    n += (a*(a+1)*(a+2)//6 if i == j == k else a*(a+1)//2*c if i == j else a*b*(b+1)//2 if j == k else a*b*c)
    return n

def start_seed(q, k): return tuple((2*j-1-q if j <= q else j) if 2*j > q else 0 for j in range(k+1))

def short(o): return " ".join("%d^%d" % (H, o.count(H)) for H in sorted(set(o)))

def first_sequences(q, k, quad, nmax, pencil=True):
    """count5.sequences: (n, u_k, u_(k-1)) -> best (parameters - quadratic conditions, orders). pencil=False forbids
    stages without parameters (nodes = roots of a determinant, E5 Sec. 4), which fp6.jl/fpt.jl do not support."""
    best = {}; layer = {(start_seed(q, k), 0): (0, ())}
    for n in range(nmax+1):
        for (u, H0), (s, o) in layer.items():
            key = (n, u[k], u[k-1])
            if key not in best or best[key][0] < s: best[key] = (s, o)
        new = {}
        for (u, H0), (s, o) in layer.items():
            for H in range(max(H0, 2), k+1):
                if u[H] == 0: continue
                f = u[H]-2*u[H-1]+u[H-2]
                if u[H-1] > 0 and (f < 0 or (f == 0 and (u[H-1] < 4 or u[H-2] > 0))): continue
                if f == 0 and not pencil and u[H-1] > 0: continue
                c = quad(H)
                if c > 900: continue
                z = (tuple(max(0, x-1) if j <= H else x for j, x in enumerate(u)), H); t = (s+f-c, o+(H,))
                if z not in new or new[z][0] < t[0]: new[z] = t
        layer = new
    return best

def first_parts(K, nextra=30):
    """all (X1, w1, surplus, seed, orders) with the proved bounds and surplus >= 0; the best per (X1, w1)"""
    out = {}
    for name, q, M, v, prof in SEEDS2:
        if q < K+1 or q > K+QMAXD: continue
        def quad(H, v=v, prof=prof): return conds(H, v, prof)
        for pen in (False, True):
          for (n, w, l), (s, o) in first_sequences(q, K, quad, nextra, pen).items():
            if w < 1 or l > w: continue
            ok = 2*w <= K-2 and 2*w <= 2*K-q
            t = s-(w*(w+1)//2-w-l*(l+1)//2)
            if t < 0: continue
            X1 = M+1+n; nq = sum(quad(H) for H in o)
            rec = dict(X1=X1, w1=w, l1=l, surplus=t, seed=name, quad=nq, orders=short(o), bounds_ok=ok, pencil=pen,
                       beyond=max(o) > 2*v+1 if o else False)
            if pen and (X1, w, name, False) in out and out[(X1, w, name, False)]["surplus"] >= t: continue
            key = (X1, w, name, pen)
            if key not in out or out[key]["surplus"] < t: out[key] = rec
    return sorted(out.values(), key=lambda r: (r["X1"], -r["surplus"]))

def word(o, u0, e):
    """letters at the beginning of each level after the first stage: T/t triple, E three special nodes, P/p two left, X other"""
    u = list(u0); w = ""; last = None
    for j in o:
        p = u[j]-2*u[j-1]+u[j-2]; f = u[j-2]
        if last is not None and j > last and f > 0:
            if j == e: L = "t" if f == 1 else "p" if f == 2 else "x%d" % f
            else: L = ("T" if p == 0 else "") if f == 1 else ("E" if p == 0 else "P") if f == 2 else "X%d" % f
            w += L
        u = [max(0, x-1) if i <= j else x for i, x in enumerate(u)]; last = j
    return w

def second_parts(opening, e, nmax):
    """DP over level sequences. Returns dict (n, w, l) -> (s - tr, s, tr, orders). count13 rules for open15 / Ialpha,
    count5 rules (no triples) for reflected seeds."""
    if opening == "open15": u0 = tuple([0]*7+[2, 5, 8]+list(range(10, e+3))); n0, par0, starts = 15, 0, (8,)
    elif opening == "Ialpha": u0 = tuple([0]*5+[1, 3, 6]+list(range(8, e+3))); n0, par0, starts = 11, 1, (7, 8)
    else:
        q, M = opening
        u0 = tuple(list(start_seed(q, e))+[e+1, e+2]); n0, par0 = M+1, 0; starts = tuple(H for H in range(2, e+1) if u0[H] > 0)
    seedrule = not isinstance(opening, str)
    best = {}; layer = {(u0, 0, ()): (0, 0, ())}
    for n in range(nmax+1):
        for (u, H0, pre), (s, tr, o) in layer.items():
            if u[e-2] != 0 or u[e-1] > 1 or u[e] < 1: continue
            key = (n, u[e], u[e-1])
            if key not in best or best[key][0] < s-tr: best[key] = (s-tr, s, tr, o)
        if n == nmax: break
        new = {}
        for (u, H0, pre), (s, tr, o) in layer.items():
            Js = starts if H0 == 0 else range(H0, e+1) if seedrule else range(H0, min(e, H0+1)+1)
            for j in Js:
                if u[j] == 0: continue
                p = u[j]-2*u[j-1]+u[j-2]; isnew = H0 > 0 and j > H0
                if p < 0: continue
                if seedrule:
                    if u[j-1] > 0 and p == 0 and (u[j-1] < 4 or u[j-2] > 0): continue
                elif isnew and p == 0 and (u[j-2] > 2 or (u[j-2] == 2 and not 12 <= j < e)): continue
                npre = pre+(j,) if len(pre) < 5 else pre
                if opening == "open15" and npre == (8, 9, 9, 10, 10): continue
                if opening == "Ialpha" and npre[:4] in ((7, 8, 8, 8), (7, 8, 8, 9)): continue
                ntr = tr+(1 if isnew and u[j-2] == 1 and not seedrule else 0)
                z = (tuple(max(0, x-1) if i <= j else x for i, x in enumerate(u)), j, npre if len(npre) < 5 else (0,))
                t = (s+p, ntr, o+(j,))
                if z not in new or (new[z][0]-new[z][1]) < (t[0]-t[1]): new[z] = t
        layer = new
    return {k: v+(n0, par0, u0) for k, v in best.items()}

def chain(w, l): return w+w*(w+1)//2-l*(l+1)//2

OPENINGS = ["open15", "Ialpha", (12, 19), (14, 25), (16, 31)]

def oname(op): return op if isinstance(op, str) else "seed%d" % op[0]

def all_second(e, nextra):
    L = []
    for op in OPENINGS:
        if op == "Ialpha" and e > 11: continue
        for (n, w, l), (vis0, s, tr, o, n0, par0, u0) in second_parts(op, e, nextra).items():
            L.append(dict(opening=oname(op), e=e, R0=n0+n, w2=w, l2=l, params=s+par0, triples=tr, orders=short(o),
                          word=word(o, u0, e)))
    return L

# known failures and exclusions (matched on p, K, e, X1, R0, opening); text is quoted from the notes named
def notes_for(p, K, e, f, s):
    N = []
    if K == 14 and f["X1"] == 47: N.append("X1(14)=47: searches g14e, fd..fh (E12 Sec. 6, E14, SUPERVISOR_STATE item 9) found no first part [N]")
    if K == 16 and f["X1"] <= 66 and not f.get("pencil"): N.append("K=16: fpt.jl points degenerate, fp6hp.jl did not converge (E32 Sec. 6) [N]")
    if f.get("pencil"): N.append("first part has stages without parameters (pencil): not programmed in fpt.jl (E32 Sec. 3)")
    if s["opening"] == "open15" and e == 13 and s["R0"] == 38: N.append("TEq (l=1): searches q29_1, q29_2 no zero (E13) [N]")
    if s["opening"] == "open15" and e == 15 and s["R0"] in (51, 52) and K == 14: N.append("searched with K=14 (T32*, U32a, V32e*, E32 Sec. 5): no zero [N]")
    if s["opening"] == "open15" and e == 15 and s["R0"] in (51, 52) and K == 15 and f["X1"] == 58: N.append("searched (W33a, X33e1, E32 Sec. 5): no zero [N]")
    if not isinstance(s["opening"], str) or s["opening"].startswith("seed"):
        if p == 32 and s["R0"] == 53: N.append("Q32a/b (E12 Sec. 6): no good zero [N]")
    return N

def main():
    pmin, pmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (17, 42)
    slack = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    t0 = time.time(); FP = {}; SP = {}
    for K in range(7, KMAX+1):
        FP[K] = first_parts(K, NEXTRA if K >= 15 else 32)
        print("first parts K=%d: %d structures (%.1f s)" % (K, len(FP[K]), time.time()-t0), flush=True)
    for e in range(8, EMAX+1):
        SP[e] = all_second(e, 4*e)
        print("second parts e=%d: %d structures (%.1f s)" % (e, len(SP[e]), time.time()-t0), flush=True)
    json.dump({"first": {str(k): v for k, v in FP.items()}, "second": {str(k): v for k, v in SP.items()}}, open("parts2.json", "w"))
    allrec = []; summary = []
    for p in range(pmin, pmax+1):
        recs = []
        for K in range(7, KMAX+1):
            e = p-3-K
            if e < 8 or e > K+1 or e not in SP: continue
            firsts = []
            for f in FP[K]:
                if not f["bounds_ok"]: continue
                f = dict(f); f["built"] = [nm for x, w0, nm in BUILT1.get(K, []) if x == f["X1"] and w0 == f["w1"]]
                firsts.append(f)
            for x, w0, nm in BUILT1.get(K, []):
                if not any(f["X1"] == x and f["w1"] == w0 for f in firsts):
                    firsts.append(dict(X1=x, w1=w0, l1=0, surplus=0, seed="(built)", quad=None, orders="built", bounds_ok=True, pencil=False, built=[nm]))
            for f in firsts:
                I = K-f["w1"]
                for s in SP[e]:
                    w, l = s["w2"], s["l2"]
                    if w > I-1 or 2*w > K+1: continue
                    S = s["params"]+2+I-chain(w, l); vis = S-s["triples"]-1
                    gain = min(f["surplus"], f["w1"])   # free marks: at most w1 directions of the first part's family
                    if vis < 0 and vis+gain < 0: continue
                    recs.append(dict(p=p, total=f["X1"]+K+s["R0"], K=K, e=e, I=I, first=f, second=s, surplus2=S, visible2=vis,
                                     joint_only=vis < 0, built1=bool(f["built"]),
                                     built2=BUILT2.get((s["opening"], e, s["R0"], w, l)), notes=notes_for(p, K, e, f, s)))
        if not recs: continue
        rec = RECORD.get(p)
        def mins(F): v = [r["total"] for r in recs if F(r)]; return min(v) if v else None
        m_all = mins(lambda r: True); m_fixed = mins(lambda r: not r["joint_only"])
        m_nopen = mins(lambda r: not r["joint_only"] and not r["first"]["pencil"])
        m_built = mins(lambda r: r["built1"] and r["built2"])
        m_b1 = mins(lambda r: r["built1"] and not r["joint_only"])
        summary.append((p, rec, m_all, m_fixed, m_nopen, m_b1, m_built))
        lim = (rec-1) if rec else m_all+slack
        keep = {}
        for r in recs:
            if r["total"] > max(lim, m_all): continue
            f, s = r["first"], r["second"]
            k = (r["total"], r["K"], r["e"], f["X1"], f["w1"], f["pencil"], s["opening"], s["R0"], s["w2"], s["l2"])
            sc = (r["built1"], r["visible2"] + min(f["surplus"] or 0, f["w1"]))
            if k not in keep or (keep[k]["built1"], keep[k]["visible2"] + min(keep[k]["first"]["surplus"] or 0, keep[k]["first"]["w1"])) < sc: keep[k] = r
        L = sorted(keep.values(), key=lambda r: (r["total"], r["joint_only"], r["first"]["pencil"], not r["built1"], -r["visible2"]))
        print("\norder %d: record %s; least count %s (all), %s (fixed marks), %s (fixed marks, no pencil stages), %s (built first part), %s (both parts built)" % (
            p, rec, m_all, m_fixed, m_nopen, m_b1, m_built))
        for r in L[:30]:
            f, s = r["first"], r["second"]
            print("  %3d = %d+%d+%d  K %d e %d I %d | first %s w1 %d surplus %s quad %s %s%s%s | second %s %s w2 %d l2 %d vis %d%s [%s] %s" % (
                r["total"], f["X1"], r["K"], s["R0"], r["K"], r["e"], r["I"], f["seed"], f["w1"], f["surplus"], f["quad"], f["orders"],
                (" PENCIL" if f["pencil"] else "")+(" BEYOND2v+1" if f.get("beyond") else ""), " BUILT1:" + "/".join(f["built"]) if f["built"] else " hyp1",
                s["opening"], s["word"] or "-", s["w2"], s["l2"], r["visible2"], " JOINT-ONLY" if r["joint_only"] else "", s["orders"],
                "BUILT2:"+r["built2"] if r["built2"] else "hyp2"))
            for nt in r["notes"]: print("        note: " + nt)
        allrec += L
    print("\nsummary: p, record, least (all), fixed marks, fixed+no pencil, built first part, both built")
    for x in summary: print("  ", x)
    json.dump(allrec, open("recipes2_%d_%d.json" % (pmin, pmax), "w"), default=str)
    print("\ntime %.1f s" % (time.time()-t0))

if __name__ == "__main__": main()
