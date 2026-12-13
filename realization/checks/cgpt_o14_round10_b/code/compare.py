"""Compare our exact Newton-group data (logs/<key>.log, RESULT lines of branch10.jl) with ChatGPT's round-10 log
(cgpt/order14-24/bb/round10/checks.log, read as data). Match by base key and Puiseux string (ChatGPT's root values
in parentheses removed; the sign of a negative first slope dropped, since our trees at X = infinity use 1/X), as
multisets. Compared: orders of X, E3, n6, D, u, T, c, delta, the determinant order v(h) and v(tau).
usage: compare.py CHATGPT_LOG OUR_LOG_DIR"""
import re, sys, collections, pathlib
cg = collections.defaultdict(list)
for line in open(sys.argv[1]):
    m = re.match(r'^(\w+) (\d+) (\d+) (\d+) (\w+) (.*?) D \d+ ord .* vals ([-\d ]+) value (-?\d+) (.*)$', line)
    if not m:
        continue
    key, idx, d, e, _, path, vals, value, rest = m.groups()
    path = re.sub(r'\([^)]*\)', '', path).strip()
    path = re.sub(r'^-', '', path)
    vals = list(map(int, vals.split()))
    t = re.search(r'tau (-?\d+)', rest)
    tau = int(t.group(1)) if t else None
    cg[key].append(dict(idx=int(idx), d=int(d), e=int(e), path=path, vals=vals, h=int(value), tau=tau))
ours = collections.defaultdict(list)
for f in pathlib.Path(sys.argv[2]).glob('*.log'):
    for line in open(f):
        m = re.match(r'^RESULT \[(\w+)\] leaf:(.*?) \| e=(\d+) absdeg=(\d+) \| prec \d+ \| vals X E3 n6 D u T c s beta delta: ([->=\d ]+) \| v\(h\) (\S+) \| v\(tau\) (\S+)', line)
        if not m:
            continue
        key, path, e, d, vals, h, tau = m.groups()
        ours[key].append(dict(path=path.strip(), e=int(e), d=int(d), vals=vals.split(), h=h, tau=tau))
def norm(v):
    return [int(x) if not x.startswith('>=') else x for x in v]
agree = disagree = 0; notdone = []
for key in sorted(cg):
    for g in sorted(cg[key], key=lambda r: r['idx']):
        cand = [o for o in ours.get(key, []) if o['path'] == g['path'] and o['e'] == g['e'] and o['d'] == g['d']]
        sel = [8 - 1]
        gv = g['vals'][:7] + [g['vals'][9]]
        hit = None
        for o in cand:
            ov = o['vals'][:7] + [o['vals'][9]]
            okv = all((isinstance(a, int) and a == b) or (isinstance(a, str) and int(a[2:]) <= b) for a, b in zip(norm(ov), gv))
            okh = o['h'] == str(g['h'])
            okt = g['tau'] is None or o['tau'] == str(g['tau']) or (o['tau'].startswith('>=') and int(o['tau'][2:]) <= g['tau'])
            if okv and okh and okt:
                hit = o; break
        if hit:
            ours[key].remove(hit); agree += 1
            full = not any(str(x).startswith('>=') for x in hit['vals']) and not hit['tau'].startswith('>=')
            print(f"{key}{g['idx']:<3} d={g['d']:<3} e={g['e']:<2} {g['path']:<55} agree{'' if full else ' (a lower bound on our side: ' + ' '.join(hit['vals']) + ' tau ' + hit['tau'] + ')'}")
        elif cand:
            disagree += 1
            print(f"{key}{g['idx']:<3} DISAGREE: ChatGPT {gv} h {g['h']} tau {g['tau']}; ours {[ (o['vals'], o['h'], o['tau']) for o in cand]}")
        else:
            notdone.append(f"{key}{g['idx']}")
print(f"agree {agree}, disagree {disagree}, not computed by us {len(notdone)}: {' '.join(notdone)}")
