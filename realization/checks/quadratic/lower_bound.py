"""(a) j+1 <= delta^2+3 delta+1 with delta = d_{j+2}-d_j for all j+2 <= k; (b) the recursion-free bound of
Corollary 2, d_k >= (k-2)^1.5/3 - 3k/4; (c) blocks, f and |D_j cap block| for M=7, j=21 and 26;
(d) the degrees j with s in D_j form an interval; mean length; (e) |D_j cap I| <= f-1 on every block."""
import sys
from construct import build_mod, Fp
from verify_mod import analyze
for M in range(2, int(sys.argv[1]) + 1):
    k = M * (M + 1) // 2; A = [[x.v for x in r] for r in build_mod(M, seed=40 + M).normalized()]; n = len(A)
    _, out = analyze(A, Fp.P, k, pivots=True)
    d = [o["rankX"] - o["j"] - 1 for o in out]; assert d[k] >= (k - 2) ** 1.5 / 3 - 0.75 * k
    slack = []
    for j in range(k - 1):
        dl = d[j + 2] - d[j]; assert j + 1 <= dl * dl + 3 * dl + 1; slack.append((dl, dl * dl + 3 * dl + 1, j + 1))
        NE = out[j + 2]["pE"] - out[j]["pE"]; NF = out[j + 2]["pF"] - out[j]["pF"]; D = out[j]["pE"] - out[j]["pF"]
        assert len(NF) == dl and len(NE) == dl + 2 and len(D) == j + 1
        cuts = [-1] + sorted(NE | NF) + [n]; blk = []
        for u, v in zip(cuts, cuts[1:]):
            cnt = sum(u < s < v for s in D); f = sum(s > u for s in NE) - sum(s > u for s in NF)
            assert cnt == 0 or cnt <= f - 1
            if cnt: blk.append((cnt, f))
        if M == 7 and j in (21, 26):
            print(f"  M=7 j={j}: delta={dl}, (|D_j cap I|, f) on nonempty blocks: {blk}, D_j in N_F: {len(D & NF)}")
    tot = 0; mx = 0; empty = 0
    for s in range(n):
        J = [o["j"] for o in out if s in o["pE"] and s not in o["pF"]]
        if not J: empty += 1; continue
        assert J == list(range(J[0], J[-1] + 1)); tot += len(J); mx = max(mx, len(J)) if s else mx
    assert tot == (k + 1) * (k + 2) // 2
    print(f"M={M} k={k} n={n}: inequality holds for j=0..{k-2}; last (delta, delta^2+3delta+1, j+1) = {slack[-1]}, min delta/sqrt(j+1) = "
          f"{min(a/c**.5 for a,_,c in slack):.2f}; mean interval {tot/n:.2f} = {tot/n/k**.5:.3f} sqrt(k), max without stage 1 {mx}, stages never in any D_j: {empty}", flush=True)
    if M <= 7: print("  d =", d)
