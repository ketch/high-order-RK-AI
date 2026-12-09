"""For every commit of stage_bounds.md and README.md: parse the ERK table (order | lower | upper ...) and report
orders where the table at that commit is better (higher lower bound or lower upper bound) than the state implied
by events.csv at the commit's author time. Such a case would mean that events.csv dates a change too late.
Only the first integer of each cell is used. Usage: python3 -I tables_vs_events.py <events.csv> <repo>"""
import re, subprocess, sys, csv, datetime as dt
sys.path.insert(0, '.')
from compare import state, ev, key
repo = sys.argv[2]
def git(*a): return subprocess.run(['git', '-C', repo, *a], capture_output=True, text=True).stdout
for path in ['stage_bounds.md', 'README.md']:
    print('=====', path)
    for line in git('log', '--reverse', '--format=%h %aI', '--', path).splitlines():
        h, d = line.split()
        t = key(d)
        txt = git('show', f'{h}:{path}')
        st = state(ev, t)
        issues = []; rows = []
        L_ = txt.splitlines()
        for i, ln in enumerate(L_):
            if ln.startswith('| explicit, order'):
                ords = [c.strip() for c in ln.strip().strip('|').split('|')[1:]]
                low = [c.strip() for c in L_[i + 2].strip().strip('|').split('|')[1:]]
                up = [c.strip() for c in L_[i + 3].strip().strip('|').split('|')[1:]]
                for o, a, b in zip(ords, low, up):
                    if o.isdigit(): rows.append(f'| {o} | {a} | {b} |')
        for ln in rows + L_:
            m = re.match(r'\|\s*(\d+)\s*\|([^|]*)\|([^|]*)\|', ln)
            if not m: continue
            p = int(m.group(1))
            if not 1 <= p <= 31: continue
            nums = [re.findall(r'\d+', m.group(i)) for i in (2, 3)]
            if not nums[0] or not nums[1]: continue
            lo, up = int(nums[0][0]), int(nums[1][0])
            L, E, N = st[p]
            best = min(x for x in (E, N) if x is not None) if (E or N) else None
            if L is not None and lo > L: issues.append(f'p={p} lower {lo}>{L}')
            if best is not None and up < best: issues.append(f'p={p} upper {up}<{best}')
        print(h, t, f'rows={len(rows)}' if rows else '', '; '.join(issues) if issues else 'ok')
