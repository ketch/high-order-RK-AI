"""tally_logs.py -- checker A: own tally of h1_next's logs (data claims of Sections 3.1, 3.2).  Reads only the logs."""
import json, glob, collections
D = '../../h1_next/logs/'
def recs(f):
    for line in open(f):
        line = line.strip()
        if line.startswith('{'):
            yield json.loads(line)
print('== 3.1 kills (d_chain, d_pointmix, d_sparse, d_gapfam) ==')
sp = seqs = early = early_bm1 = 0; viol = 0; maxn_bm1 = 0; bad_x = 0; bs = collections.Counter(); lamfail = 0
spaces = set(); dpk = 0; fnext = 0
for f in ['d_chain.log', 'd_pointmix.log', 'd_sparse.log', 'd_gapfam.log']:
    for d in recs(D + f):
        if d['b'] < 3: continue
        sp += 1; bs[d['b']] += 1
        if d['x'] > 2 * d['b'] - 2: bad_x += 1
        for s in d['seqs']:
            seqs += 1
            if s['n'] < d['x']:
                early += 1
                if s['n'] > 2 * (d['b'] - s['b2']): viol += 1
                if s['claimD'] != (s['n'] <= 2 * (d['b'] - s['b2'])): print('flag mismatch', s)
                if s['b2'] == d['b'] - 1:
                    early_bm1 += 1; maxn_bm1 = max(maxn_bm1, s['n'])
                if not s.get('lamD', True): lamfail += 1
                if s.get('dPK') != d['b'] - s['b2']: dpk += 1
                if not s.get('fnext_in_P', True): fnext += 1
print('spaces (b>=3)', sp, 'by b', dict(sorted(bs.items())), 'sequences', seqs, 'early down', early,
      'with b2=b-1', early_bm1, 'max n there', maxn_bm1, 'Claim D violations', viol, 'lam<=b-b2 fails', lamfail,
      'dPK != b-b2', dpk, 'fnext not in P', fnext, 'x > 2b-2', bad_x)
print('== 3.2 partial (p_*.log, partial_*.log) ==')
cnt = collections.Counter(); blk = collections.Counter(); nmax = collections.defaultdict(int); n2b2 = 0; nsp = 0
for f in sorted(glob.glob(D + 'p_*.log') + glob.glob(D + 'partial_*.log')):
    for d in recs(f):
        nsp += 1
        for r in d.get('recs', []):
            nmax[d['b']] = max(nmax[d['b']], r['n'])
            if r['n'] >= 2 * d['b'] - 2: n2b2 += 1
            if r['n'] > 2 * (d['b'] - r['b2']):
                cnt[(d['b'], d['x'], r['n'], r['xp'], r['b2'], r['kill_n'], os.path.basename(f) if False else '')] += 1
        if d['b'] == 3 and d['x'] >= 5 and 'nblk' in d:
            for L in d['nblk']:
                blk[L] += 1
import os
print('spaces', nsp, 'records with n >= 2b-2:', n2b2, 'largest n followed by a down stage, by b:', dict(sorted(nmax.items())))
for k, v in sorted(cnt.items()): print('  n > 2(b-b2):', k[:6], v)
print('b = 3, x >= 5: first-block lengths (all files with nblk):', dict(sorted(blk.items())))
print('== Lemma A (iii) data: deg W(n) = deg W when b2 = b - 1 (d_chain_lemA, d_gap_lemA, test_gap2) ==')
yes = tot = nyes = ntot = 0
for f in ['d_chain_lemA.log', 'd_gap_lemA.log', 'test_gap2.log']:
    for d in recs(D + f):
        for s in d['seqs']:
            if s['n'] >= d['x'] or 'dn' not in s: continue
            if s['b2'] == d['b'] - 1:
                tot += 1; yes += (s['dn'] == s['d'])
            else:
                ntot += 1; nyes += (s['dn'] == s['d'])
print('b2 = b-1: deg equal in %d of %d; b2 < b-1: deg equal in %d of %d (fails in %d)' % (yes, tot, nyes, ntot, ntot - nyes))
