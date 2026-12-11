"""Summarize prefix_test.log: for the methods of depth p, check dim E_l >= 2l, dim Fhat_k >= k-1+[beta mu' != 0],
dim E + dim Fhat (+1 for odd q with beta mu' = 0: the column e_n) <= s_m, and s_m >= L(q)."""
import re, sys
cur = None; bad = 0; tot = 0; orthmax = 0.0; werr = 0.0; outmax = 0.0; tight = []
for l in open(sys.argv[1]):
    if l.startswith('=='): cur = l.split()[1]; d10 = 'd10_' in cur; continue
    m = re.search(r' m=(\d+) a=(\d+) s_m=(\d+): max\|bA\^a outside I_m\|=([^,]+), weighted conds \|w\|<=m: ([^,]+),', l)
    if m:
        sm = int(m.group(3))
        if not d10: outmax = max(outmax, float(m.group(4))); werr = max(werr, float(m.group(5)))
        continue
    m = re.search(r'q=(\d+): L\(q\)=(\d+) \w+; dim E_(\d+)=(\d+) .*dim Fhat_(\d+)=(\d+), \[beta mu. != 0\]=(\d), max\|Fhat.E\|=([^,]+),', l)
    if m and not d10:
        q, Lq, lE, dE, k, dF, nz = [int(x) for x in m.groups()[:7]]; orth = float(m.group(8))
        tot += 1; orthmax = max(orthmax, orth)
        extra = 1 if (q % 2 == 1 and nz == 0) else 0
        cnt = dE + dF + extra
        ok = dE >= 2 * lE and dF >= k - 1 + nz and cnt <= sm and sm >= Lq and cnt >= Lq
        if cnt == sm: tight.append((cur, q))
        if not ok: bad += 1; print('FAIL', cur, l.strip(), sm)
print(f'depth = p methods: max |b A^a outside I_m| = {outmax}, max rel. error of weighted conditions = {werr:.3g}')
print(f'prefix cuts with q >= 4 checked: {tot}, failures: {bad}, max |Fhat.E| = {orthmax:.3g}')
print(f'cuts where the count dim E + dim Fhat (+ e_n) equals s_m: {len(tight)}', sorted(set(q for _, q in tight)))
