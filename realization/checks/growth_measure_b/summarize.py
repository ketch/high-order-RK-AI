# Checker B: summarize logs/out_core*.log (beam_distinct.py runs): per k, the counts dim E_k found,
# whether every realized system was verified, and the best dim E_j over all prefixes.
import re, collections, glob
res = collections.defaultdict(list); best = {}
for f in sorted(glob.glob('logs/out_core*.log')):
    L = open(f).read().splitlines()
    for i, l in enumerate(L):
        m = re.match(r'k (\d+) B (\d+) lam (\S+) seed (\d+): d_k (\d+) -> dim E_k = (\d+); stages (\d+); game d \[(.*?)\];', l)
        if not m:
            continue
        k, B, lam, seed, dk, dE, n, d = m.groups()
        k = int(k); d = [int(x) for x in d.split(',')]
        ok = i + 1 < len(L) and 'admissible at k: True' in L[i + 1] and 'matches game d: True' in L[i + 1]
        res[k].append((int(dE), int(B), float(lam), int(seed), ok, int(n)))
        for j in range(k + 1):
            v = d[j] + j + 1
            if j not in best or v < best[j]:
                best[j] = v
for k in sorted(res):
    c = collections.Counter(r[0] for r in res[k])
    print(f"k {k}: runs {len(res[k])}, dim E_k found {dict(sorted(c.items()))}, all verified {all(r[4] for r in res[k])}, "
          f"n = dim E_k in all {all(r[0] == r[5] for r in res[k])}, min {min(c)} (B of best: {sorted(set(r[1] for r in res[k] if r[0] == min(c)))})")
print("best dim E_j over all prefixes:", {j: best[j] for j in sorted(best)})
