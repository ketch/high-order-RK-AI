"""Summary of my exact family logs: counts by b over the first NMAX lines of each run (NMAX = the note's line count for the
replicas), and agreement with the note's logs.  usage: python3 -B summarize.py"""
import re, os, subprocess
N = '../../h1_lemmaIprime/logs/'
RUNS = [('fx_backchain_s11.log', 'fx_backchain_partial.log'), ('fx_backchain_s41.log', 'fx_backchain2.log'),
        ('fx_backsharp_s12.log', 'fx_backsharp_partial.log'), ('fx_backsharp_s42.log', 'fx_backsharp2.log'),
        ('fx_pointmix_s13.log', 'fx_pointmix.log'), ('fx_sparsepoly_s14.log', 'fx_sparsepoly.log'), ('fx_backward_s15.log', 'fx_backward.log'),
        ('fx_algchain_s71.log', None), ('fx_backchain_s101_b5.log', None)]
pat = re.compile(r'k=(\d+) x=(\d+) b=(\d+) HJ=(\d) wt=(\d+) levels=(\[[^\]]*\]) rankW=(\d+) H=(\d) S2capK=(\d+) sing=(\d) p41:(bad|\[[^\]]*\])')
def lines(fn):
    return [l for l in open(fn) if pat.search(l)]
tot = {}
for mine, theirs in RUNS:
    if not os.path.exists('logs/' + mine): print(mine, 'missing'); continue
    L = lines('logs/' + mine)
    nmax = len([l for l in open(N + theirs) if 'levels=' in l and not l.startswith('  ')]) if theirs else len(L)
    L = L[:nmax]
    st = {}
    for l in L:
        k, x, b, HJ, wt, lev, rk, H, s2k, sing, p41 = pat.search(l).groups()
        b = int(b); lev = eval(lev); p = st.setdefault(b, dict(n=0, sec=0, lev3=0, kill=0, notH=0, sing=0, p41diff=0, p41bad=0, H_with_S2K=0))
        p['n'] += 1; p['sec'] += len(lev) >= 2; p['lev3'] += len(lev) > 2; p['kill'] += (lev[-1] if lev else 0) == int(x) + b
        p['notH'] += H == '0'; p['sing'] += sing == '1'; p['H_with_S2K'] += (H == '1' and int(s2k) > 0)
        if p41 == 'bad': p['p41bad'] += 1
        elif eval(p41) != lev: p['p41diff'] += 1
    cmp = subprocess.run(['python3', '-B', 'compare_logs.py', 'logs/' + mine, N + theirs], capture_output=True, text=True).stdout.strip().split('\n')[-1] if theirs else '(no note log: new sample)'
    print('%s (first %d spaces): %s' % (mine, nmax, cmp))
    for b in sorted(st):
        print('   b=%d %s' % (b, st[b]))
        t = tot.setdefault((theirs is not None, b), dict((key, 0) for key in st[b]))
        for key in st[b]: t[key] += st[b][key]
print('TOTALS (replicas of the note\'s runs / new samples):')
for key in sorted(tot): print('  ', 'replicas' if key[0] else 'new', 'b=%d' % key[1], tot[key])
