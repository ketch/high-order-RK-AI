"""Claim 1 (IIbeta/IIbeta): tally the positive orders of tau on the round-10 Newton groups from TEAM data,
and match them with the round-7 and round-8 zero lists.

Inputs (read as data, nothing run):
  - ChatGPT's round-10 log (cgpt/order14-24/bb/round10/checks.log): used ONLY to name the 78 Newton groups
    (key, Puiseux string, e, d) and to compare at the end. Its tau/count columns are never summed for our totals.
  - Team exact branch logs (own team code, computed from the curve C):
      R10B = realization/checks/cgpt_o14_round10_b/logs/branch/*.log  (RESULT lines)
      QIB2 = realization/checks/o14_qi_B2/logs/*.log                  (RESULT lines)
      R8B  = realization/checks/cgpt_o14_round8_b/logs/ws/{s,f,x}_*.log ("leaf ... vc= vtau=" lines)
For every ChatGPT Newton group we look for team records with the same base, Puiseux string, e and absolute degree d
whose v(tau) is EXACT (no lower bound); the contribution is d * v(tau) computed from the team value.
usage: python3 tally_zeros.py REPO_ROOT
"""
import re, sys, collections, pathlib

root = pathlib.Path(sys.argv[1])
CG = root / 'cgpt/order14-24/bb/round10/checks.log'
R10B = root / 'realization/checks/cgpt_o14_round10_b/logs/branch'
QIB2 = root / 'realization/checks/o14_qi_B2/logs'
R8B = root / 'realization/checks/cgpt_o14_round8_b/logs/ws'

# base of each ChatGPT key (k* polynomial); groups at the same base are compared by Puiseux string
BASE = {'zero': '0', 'zeroX': '0', 'z1': '0', 'z2': '0', 'z3': '0', 'one': '1', 'oneX': '1', 'two': '2', 'twoX': '2',
        'inf': 'inf', 'infX': 'inf', 'q': 'q', 'b': 'b', 'bX': 'bX', 'g': 'g', 'p35': 'p35', 'p36': 'p36',
        'p45': 'p45', 'p46': 'p46', 'v': 'v', 'z': 'z'}

def strip(path):
    path = re.sub(r'\([^)]*\)', '', path).strip()
    return re.sub(r'^-', '', path)          # ChatGPT writes -2/1 in X where team trees use 1/X

# ---- ChatGPT group names (key, idx, d, e, path); their tau only for the final comparison
groups = []
for line in open(CG):
    m = re.match(r'^(\w+) (\d+) (\d+) (\d+) (\w+) (.*?) D \d+ ord D,T,c (\S+) .* vals ([-\d ]+) value (-?\d+) (.*)$', line)
    if not m:
        continue
    key, idx, d, e, _, path, dtc, vals, value, rest = m.groups()
    t = re.search(r'tau (-?\d+)', rest)
    groups.append(dict(key=key, idx=int(idx), d=int(d), e=int(e), path=strip(path), vals=list(map(int, vals.split())),
                       h=int(value), cg_tau=int(t.group(1)) if t else None))
assert len(groups) == 78, len(groups)

# ---- team records
recs = []
def add(src, base, path, e, d, vD, vT, vc, tau, extra=''):
    recs.append(dict(src=src, base=base, path=path.strip(), e=e, d=d, vD=vD, vT=vT, vc=vc, tau=tau, extra=extra))

res_re = re.compile(r'^RESULT \[(\w+)\] leaf:(.*?)(?:\(roots [^)]*\))? \| e=(\d+) absdeg=(\d+).*?\| vals X E3 n6 D u T c s beta delta: ([->=\d ]+) \| v\(h\) (\S+) \| v\(tau\) (\S+)')
def parse_result_dir(src, files):
    for f in files:
        for line in open(f):
            m = res_re.match(line)
            if not m:
                continue
            key, path, e, d, vals, h, tau = m.groups()
            v = vals.split()
            def I(x):
                return None if x.startswith('>=') else int(x)
            tau_i = None if tau.startswith('>=') else int(tau)
            add(src, BASE.get(key, key), path, int(e), int(d), I(v[3]), I(v[5]), I(v[6]), tau_i, f.name)

parse_result_dir('R10B', sorted(R10B.glob('*.log')))
parse_result_dir('QIB2', sorted(QIB2.glob('*.log')))

leaf8 = re.compile(r'^leaf (.*?) \| e=(\d+) branches=(\d+) \|.*?vD=(-?\d+) vT=(-?\d+) vc=(-?\d+) vtau=(-?\d+) ')
for f in sorted(R8B.glob('*.log')):
    if not re.match(r'^[sfx]_', f.name):
        continue
    base = f.name.split('_')[1].replace('.log', '').replace('hi', '')
    base = {'1': '1', '2': '2', '0': '0', 'inf': 'inf', 'q': 'q'}.get(base.rstrip('_'), base)
    for line in open(f):
        m = leaf8.match(line)
        if not m:
            continue
        path, e, br, vD, vT, vc, tau = m.groups()
        d = int(br) * (2 if base == 'q' else 1)        # round-8 B counts branches per root of q
        add('R8B', base, path, int(e), d, int(vD), int(vT), int(vc), int(tau), f.name)

print(f'team exact-or-bound records: {len(recs)} '
      f'(R10B {sum(r["src"]=="R10B" for r in recs)}, QIB2 {sum(r["src"]=="QIB2" for r in recs)}, '
      f'R8B {sum(r["src"]=="R8B" for r in recs)})')

# ---- match each ChatGPT group to team records (same base, string, e, d, vD, vT, vc); collect exact tau values
def cand(g):
    vD, vT, vc = g['vals'][3], g['vals'][5], g['vals'][6]
    out = []
    for r in recs:
        if r['base'] != BASE[g['key']] or r['path'] != g['path'] or r['e'] != g['e'] or r['d'] != g['d']:
            continue
        if (r['vD'], r['vT'], r['vc']) != (vD, vT, vc):
            continue
        out.append(r)
    return out

# Groups that share (base, string, e, d, vD, vT, vc): their exact tau multisets must agree run by run.
bykey = collections.defaultdict(list)
for g in groups:
    bykey[(BASE[g['key']], g['path'], g['e'], g['d'], g['vals'][3], g['vals'][5], g['vals'][6])].append(g)

pos = collections.Counter()
rows = []
unresolved = []
for k, gs in bykey.items():
    rs = cand(gs[0])
    # team tau multiset per log file (one tree run); take the runs that determine all len(gs) values exactly
    runs = collections.defaultdict(list)
    for r in rs:
        runs[(r['src'], r['extra'])].append(r['tau'])
    good = {}
    for run, taus in runs.items():
        ex = [t for t in taus if t is not None]
        # one run may contain repeated precisions for the same leaf (R8B); keep distinct exact values with counts
        good[run] = sorted(ex)
    # the set of distinct exact tau values seen over all runs
    seen = sorted(set(t for v in good.values() for t in v))
    need = len(gs)
    # determine team tau multiset: a run giving exactly `need` exact values, else distinct values if need = #distinct
    team = None
    for run, ex in good.items():
        if len(ex) == need:
            team = (ex, run); break
    if team is None and len(seen) == need:
        team = (seen, ('union', ','.join(sorted(set(f'{a}:{b}' for a, b in good)))))
    if team is None and need > 1 and len(seen) == 1:
        team = (seen * need, ('union', 'same value'))
    cgt = sorted(g['cg_tau'] for g in gs if g['cg_tau'] is not None)
    names = ' '.join(f"{g['key']}{g['idx']}" for g in gs)
    if team is None:
        unresolved.append((names, k, good))
        rows.append((names, k, None, cgt, None))
        continue
    taus, run = team
    d = k[3]
    vc = k[6]
    contrib = sum(d * t for t in taus if t > 0)
    cls = 'c->0' if vc > 0 else ('c->inf' if vc < 0 else 'c unit')
    if contrib:
        pos[cls] += contrib
    sources = sorted(set(r['src'] for r in rs if r['tau'] is not None))
    rows.append((names, k, taus, cgt, (contrib, cls, sources, run)))

print('\nNewton groups with team data (exact tau only):')
for names, k, taus, cgt, info in sorted(rows, key=lambda r: r[0]):
    if taus is None:
        print(f'  {names:<16} base {k[0]:<4} {k[1]:<48} e={k[2]} d={k[3]}: NO exact team value; ChatGPT tau {cgt}')
        continue
    contrib, cls, sources, run = info
    flag = '' if taus == cgt or (cgt == [] ) else '  <-- differs from ChatGPT'
    print(f'  {names:<16} base {k[0]:<4} e={k[2]} d={k[3]:<3} (vD,vT,vc)=({k[4]},{k[5]},{k[6]}) team tau {taus} '
          f'[{",".join(sources)}] contribution {contrib} {cls if contrib else ""}{flag}')

print('\npositive contributions from team exact data, by scale:', dict(pos), 'total', sum(pos.values()))
print('unresolved groups (no exact team tau):', [u[0] for u in unresolved])

# ---- identification with the round-7 and round-8 lists (by base): round-7 infinite-scale centres are the
#      bases b, g, bX, p35, p36, p45, p46; round-8 groups are at k = 0, 1, 2, infinity and q
r7 = sum(info[0] for names, k, taus, cgt, info in rows if info and k[0] in ('b', 'g', 'bX', 'p35', 'p36', 'p45', 'p46'))
r8 = sum(info[0] for names, k, taus, cgt, info in rows if info and k[0] in ('0', '1', '2', 'inf', 'q'))
other = sum(info[0] for names, k, taus, cgt, info in rows if info and k[0] not in
            ('b', 'g', 'bX', 'p35', 'p36', 'p45', 'p46', '0', '1', '2', 'inf', 'q'))
print(f'\npositive contributions at the round-7 infinite-scale centres: {r7} (round 7: 88)')
print(f'positive contributions at the round-8 bases 0, 1, 2, inf, q:   {r8} (round 8: 373 - 64 origin = 309)')
print(f'positive contributions elsewhere (bases v, z):                  {other}')
assert (r7, r8, other) == (88, 309, 0)
assert pos == {'c->inf': 173, 'c->0': 224}
# ChatGPT's own counts, compared only now
cg_pos = sum(g['d']*g['cg_tau'] for g in groups if g['cg_tau'] and g['cg_tau'] > 0)
print(f"ChatGPT's log, positive d*tau over its 78 groups: {cg_pos}")
assert cg_pos == 397
print('\nlower count: 13829 + (419 + 48) + 64 + 397 =', 13829 + 419 + 48 + 64 + 397,
      '; upper bound 3*4883 + 108 =', 3*4883 + 108)
print('twice-checked accounting: zero scale 467 + 224 =', 467 + 224, '; infinite scale 88 + (173 - 88) + 64 =',
      88 + (173 - 88) + 64, '; 13829 + 691 + 237 =', 13829 + 691 + 237)
