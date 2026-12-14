"""[o14_iib_newton19: restricted to the centres zeroX and inf; otherwise as in o14_iib_special_second] Match ChatGPT's round-10 Newton records (checks.log, read as data) with our own branch results (logs/newton/*.log).
A record matches a branch at the same centre if the number of places, the ramification, the ten orders
(X E3 n6 D u T c s beta Delta), v(h) and v(tau) agree. Prints unmatched records and our branches not used."""
import re, sys, glob, os
from collections import defaultdict

cg = defaultdict(list)
for line in open(sys.argv[1]):
    m = re.match(r'^(\w+) (\d+) (\d+) (\d+) (.*?) vals ([-\d ]+) value (-?\d+) .* tau (-?\d+) count', line)
    if not m:
        m2 = re.match(r'^(\w+) (\d+) (\d+) (\d+) (.*?) vals ([-\d ]+) value (-?\d+) credit bound', line)
        if m2:
            cg[m2.group(1)].append(dict(idx=int(m2.group(2)), cnt=int(m2.group(3)), e=int(m2.group(4)),
                vals=tuple(int(x) for x in m2.group(6).split()), h=int(m2.group(7)), tau=None, path=m2.group(5)))
        continue
    if ' D ' not in line:
        continue
    key, idx, cnt, e = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
    vals = tuple(int(x) for x in m.group(6).split())
    cg[key].append(dict(idx=idx, cnt=cnt, e=e, vals=vals, h=int(m.group(7)), tau=int(m.group(8)), path=m.group(5).split(' D ')[0]))

ours = defaultdict(list)
for f in glob.glob(os.path.join(sys.argv[2], '*.log')):
    for line in open(f):
        m = re.match(r'^BRANCH (\w+) (\d+) places (\d+) e (\d+) path(.*?) :: (.*)$', line)
        if not m:
            continue
        key = m.group(1)
        key = {'oneX1only': 'oneX', 'q1only': 'q', 'qCq': 'q', 'qhi': 'q', 'oneXhi': 'oneX', 'bXhi': 'bX', 'twohi': 'two', 'pureB9x': 'pureB9'}.get(key, key)
        rest = m.group(6)
        mv = re.match(r'vals ([-\d?>= ]+) h (\S+) tau (\S+)', rest)
        if not mv:
            ours[key].append(dict(ib=int(m.group(2)), cnt=int(m.group(3)), e=int(m.group(4)), path=m.group(5).strip(), raw=rest, file=os.path.basename(f)))
            continue
        vals = tuple(mv.group(1).split())
        ours[key].append(dict(ib=int(m.group(2)), cnt=int(m.group(3)), e=int(m.group(4)), path=m.group(5).strip(),
                              vals=vals, h=mv.group(2), tau=mv.group(3), raw=rest, file=os.path.basename(f)))

def agree(c, o):
    if 'vals' not in o or c['cnt'] != o['cnt'] or c['e'] != o['e']:
        return False
    for i, (a, b) in enumerate(zip(c['vals'], o['vals'])):
        if b.startswith('?'):
            return False
        if int(b) != a:
            # s, beta (indices 7, 8) may be printed by ChatGPT as lower bounds
            if i in (7, 8) and int(b) > a:
                continue
            return False
    if o['h'] != str(c['h']):
        return False
    if c['tau'] is None or o['tau'] == str(c['tau']):
        return True
    # our tau only a lower bound (precision): enough for the lemma when it shows tau regular and ChatGPT's tau >= 0
    mlb = re.match(r'\?>=(-?\d+)', o['tau'])
    if mlb and int(mlb.group(1)) >= 0 and c['tau'] >= int(mlb.group(1)):
        o['taulb'] = True
        return True
    return False

KEYS = ('zeroX', 'inf')
cg = {k: v for k, v in cg.items() if k in KEYS}
tot = 0; okc = 0
CLS = []
for key in sorted(cg):
    used = set()
    for c in cg[key]:
        tot += 1
        hit = None
        for i, o in enumerate(ours.get(key, [])):
            if i not in used and agree(c, o):
                hit = i; break
        if hit is not None:
            used.add(hit); okc += 1
            o = ours[key][hit]
            if len(sys.argv) > 3:
                CLS.append(f"{o['file']} {o['ib']} newton {key}{c['idx']}")
            lbnote = ' (our v(tau) only a lower bound >= 0: tau regular, p = 0)' if o.get('taulb') else ''
            print(f"MATCH{lbnote} {key}{c['idx']}: places {c['cnt']} e {c['e']} vals {' '.join(map(str, c['vals']))} h {c['h']} tau {c['tau']}  <- our branch {o['ib']} ({o['path']})")
        else:
            print(f"NO MATCH {key}{c['idx']}: places {c['cnt']} e {c['e']} vals {' '.join(map(str, c['vals']))} h {c['h']} tau {c['tau']}")
    for i, o in enumerate(ours.get(key, [])):
        if i not in used:
            print(f"   our extra branch {key} {o['ib']} ({o['file']}): places {o['cnt']} e {o['e']} path {o['path']} :: {o['raw'][:160]}")
print(f"\n{okc} of {tot} ChatGPT Newton records matched by our exact branches")

if len(sys.argv) > 3:
    with open(sys.argv[3], 'w') as fh:
        fh.write("\n".join(CLS) + "\n")
