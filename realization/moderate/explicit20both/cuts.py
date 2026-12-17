"""cuts.py: lower bounds on the number of stages from the middle cuts, for every pairing of a known start end with a
known finish end (profiles d_k, dh_k of the record tableaux).  python3 cuts.py
Cuts used (k + l <= p - 1, writeup/proof/short_proofs.tex, eq:cut-E with lem:sep; reflection for the second even cut):
  p = 2q:   n >= q+1 + d_q + dh_(q-1)   and   n >= q+1 + d_(q-1) + dh_q
  p = 2q+1: n >= q+2 + d_q + dh_q   (the extra column x with Ax = 0, Cx = x, or b mu_1 != 0, as in thm:higher)
            n >= q+2 + d_(q+1) + dh_(q-1)   [quoted from explicit19two/NOTES.md, Section 3; used only if d_(q+1) is known]
These are necessary conditions on the profiles only; they say nothing about parameter counts."""
# d_1, d_2, ... (index k-1).  Sources: logs/dims_*.log here (records 18-22, 80-110 digits), ../../end_profiles/NOTES.md
START = {
    "T' (rec 18, both ends)":   [0,1,2,3,5,7,9,13,17,21],
    "S'' (rec 19, both ends)":  [0,1,2,3,5,7,9,12,16,20],
    "first part rec 20 (K=8)":  [0,1,2,4,6,8,11,13,17,22],
    "first part rec 21 (K=9)":  [0,1,2,4,6,8,10,13,16,21],
    "first part rec 22 (K=10)": [0,1,2,3,5,7,10,12,15,19,23],
    "first part rec 24":        [0,1,2,3,5,7,10,12,15,19,23,29],
}
FINISH = {
    "I alpha (rec 18)":         [0,1,2,3,5,7,9,12,16],
    "I alpha (rec 19)":         [0,1,2,3,5,7,9,12,16],
    "second part rec 20":       [0,1,2,3,5,7,9,11,14,19],
    "second part rec 21":       [0,1,2,3,5,7,9,11,14,19],
    "second part rec 22":       [0,1,2,3,5,7,9,11,14,19,25],
    "second part rec 23":       [0,1,2,3,5,7,9,11,14,18,23],
    "second part rec 24":       [0,1,2,3,5,7,9,11,14,18,22,28],
}
REC = {18: 39, 19: 43, 20: 47, 21: 52, 22: 56, 23: 60, 24: 65}
def get(v, k): return v[k-1] if 1 <= k <= len(v) else None
def bound(p, d, dh):
    q = p//2; L = []
    if p % 2 == 0:
        a, b = get(d, q), get(dh, q-1)
        if a is None or b is None: return None
        L.append(q+1+a+b)
        a, b = get(d, q-1), get(dh, q)
        if a is not None and b is not None: L.append(q+1+a+b)
    else:
        a, b = get(d, q), get(dh, q)
        if a is None or b is None: return None
        L.append(q+2+a+b)
        a, b = get(d, q+1), get(dh, q-1)
        if a is not None and b is not None: L.append(q+2+a+b)
    return max(L), L
for p in range(18, 25):
    print("order %d (record %d):" % (p, REC[p]))
    rows = []
    for sn, d in START.items():
        for fn, dh in FINISH.items():
            r = bound(p, d, dh)
            if r: rows.append((r[0], sn, fn, r[1]))
    for n, sn, fn, L in sorted(rows)[:8]:
        print("   %3d  %-26s + %-20s  cuts %s" % (n, sn, fn, L))
