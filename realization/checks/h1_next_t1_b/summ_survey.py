"""summ_survey.py LOGS...: summary of survey.py logs"""
import sys, json, collections
C = collections.Counter(); D = collections.Counter(); B = collections.Counter(); E = []
for fn in sys.argv[1:]:
    for l in open(fn):
        r = json.loads(l)
        if 'error' in r: E.append((fn, r['i'], r['error'])); continue
        if 'levels' not in r: C[('skipped (monomial or b out of range)',)] += 1; continue
        C[('b', r['b'], 'x', r['x'], 'killable', r['killable'])] += 1
        if r['killable']:
            if r['x'] > 2 * r['b'] - 2: D['H1 VIOLATION'] += 1
            for s in r['seqs']:
                if not s['complete']:
                    D[('incomplete', 'alg' if s['alg'] else 'stuck')] += 1; continue
                D['complete seqs'] += 1
                n = s.get('n')
                if n is not None and n > 2 * r['b'] - 2: D['THEOREM 10 VIOLATION'] += 1
                if s.get('early'):
                    b, bpp = r['b'], s['bpp']
                    D[('early down', 'b', b, 'n', n, "x'", s['xp'], "b''", bpp, 'ClaimD', s['claimD'])] += 1
                    if n == 2 * b - 2: D['T1(b) in a kill VIOLATION'] += 1
                    if bpp == b - 1:
                        D[('b\'\'=b-1', 'degU=degW', s['degU=degW'], 'M_(n+1) on Q = 0', s['M_(n+1) vanishes on Q'], 'dimP=n+1', s['dimP'] == n + 1)] += 1
                    else:
                        D[('b\'\'<b-1', 'degU=degW', s['degU=degW'])] += 1
                    D[('dim(P\' cap K) = b - b\'\'', s['dimPK'] == b - bpp)] += 1
                    D[('lam <= b - b\'\'', s['lam'] <= b - bpp)] += 1
                    if b == 3: D[('b=3: ordU - ordW', s['ordU'] - s['ordW'])] += 1
        for bl in r.get('blocks', []):
            if 'n' in bl and r['killable']:
                b = r['b']
                D[('pair in a killable space (a kill prefix)', 'b', b, 'x', r['x'], 'n', bl['n'], "x'", bl['xp'], "b''", bl['bpp'], 'ClaimD', bl['D_local'], 'U killable', bl.get('U_killable'))] += 1
                if bl['n'] == 2 * b - 2: D['T1(b) in a kill VIOLATION (partial)'] += 1
                continue
            if r['killable']:
                continue
            if 'n' in bl:
                key = ('local pair', 'b', r['b'], 'x', r['x'], 'n', bl['n'], "x'", bl['xp'], "b''", bl['bpp'], 'U killable', bl.get('U_killable'), 'local D', bl['D_local'])
                B[key] += 1
                if 'cfg' in bl: B[('n=4 configuration', 'R1', bl['cfg'].get('R1'), 'R2', bl['cfg'].get('R2'))] += 1
            else:
                B[('block end', bl['block_end'], 'alg', bl['alg'])] += 1
for k, v in sorted(C.items(), key=str): print(k, v)
print('-- kills')
for k, v in sorted(D.items(), key=str): print(k, v)
print('-- partial blocks (non-killable, b = 3)')
for k, v in sorted(B.items(), key=str): print(k, v)
print('errors:', len(E), E[:5])
