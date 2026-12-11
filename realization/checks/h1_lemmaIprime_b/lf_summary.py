"""Counts from lemma_fam.py logs (works on partial logs).  usage: python3 -B lf_summary.py LOGS"""
import sys, re
pat = re.compile(r'^(.*?)k=(\d+) x=(\d+) b=(\d+) HJ=(\d) dimS1=(\d+) dimL0=(\d+) maxLc=(\d+) hyp9=(\d) exists=(\d) sing=(\d) seq\(n/len\)=(\[[^\]]*\]) nohist\(n=(\d+),K3=(\d)\)')
T = dict(spaces=0, flags=0, L2i_viol=0, L2ii_hyp=0, L2ii_viol=0, L9_hyp=0, L9_viol=0, neither=0, neither_exists=0, sing=0,
         seqs=0, kills=0, n_eq_2bm1=0, n_eq_2bm1_closed=0, n_gt_2bm1=0, nohist=0, nohist_K3fail=0, nohist_over=0)
nmax = {}
for fn in sys.argv[1:]:
    for l in open(fn):
        m = pat.search(l)
        if not m: continue
        fl, k, x, b, HJ, dS1, dL0, mL, hyp, ex, sing, seqs, nh, k3 = m.groups()
        x, b, dL0, mL, hyp, ex = int(x), int(b), int(dL0), int(mL), int(hyp), int(ex)
        T['spaces'] += 1; T['flags'] += bool(fl.strip()); T['sing'] += int(sing)
        T['L2i_viol'] += mL > b - 1
        if dL0 == b - 1: T['L2ii_hyp'] += 1; T['L2ii_viol'] += ex
        if hyp: T['L9_hyp'] += 1; T['L9_viol'] += ex
        if not hyp and dL0 != b - 1: T['neither'] += 1; T['neither_exists'] += ex
        for s in eval(seqs):
            n = int(s.split('/')[0]); rest = s.split('/')[1]
            T['seqs'] += 1; T['kills'] += 'K' in rest
            nmax[b] = max(nmax.get(b, 0), n)
            if n == 2 * b - 1: T['n_eq_2bm1'] += 1; T['n_eq_2bm1_closed'] += 'c' in rest
            if n > 2 * b - 1: T['n_gt_2bm1'] += 1
        T['nohist'] += 1; T['nohist_K3fail'] += k3 == '0'; T['nohist_over'] += int(nh) > 2 * b - 2
print(T); print('largest first block n by b:', dict(sorted(nmax.items())))
