"""Walk the history of D. K. Zhang's ERK tables (RKResearch) and print every change of an ERK value.
Usage: python3 -I zhang_tables.py <path to RKResearch clone>
Upper: column 'ERK' of ai-generated/upper-bounds/README.md.
Lower: ERK entry (first of 'a / b / c') of the last column (ordered fields / reals) of
ai-generated/lower-bounds/README.md; if the table has a single ERK column, that one."""
import re, subprocess, sys
repo = sys.argv[1]
def git(*a):
    return subprocess.run(['git', '-C', repo, *a], capture_output=True, text=True, check=True).stdout
def clean(cell):
    cell = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', cell)
    return cell.replace('*', '').strip()
def parse(text, which):
    lines = text.splitlines()
    out = {}; header = None
    for ln in lines:
        if not ln.startswith('|'):
            if out: break
            header = None; continue
        cells = [clean(c) for c in ln.strip().strip('|').split('|')]
        if header is None:
            header = cells; continue
        if set(''.join(cells)) <= set('-: '): continue
        if not cells[0].isdigit(): continue
        p = int(cells[0])
        if which == 'upper':
            idx = [i for i, h in enumerate(header) if 'ERK' in h and 'DIRK' not in h and 'SDIRK' not in h]
            v = cells[idx[0]] if idx else None
        else:
            v = cells[-1]
            if '/' in v: v = v.split('/')[0].strip()
            elif any('ERK' == h.strip() for h in header):
                v = cells[[i for i, h in enumerate(header) if h.strip() == 'ERK'][0]]
        out[p] = (v, '|'.join(header))
    return out
for which, path in [('upper', 'ai-generated/upper-bounds/README.md'), ('lower', 'ai-generated/lower-bounds/README.md')]:
    log = git('log', '--follow', '--reverse', '--name-only', '--format=@@%h %ad', '--date=iso', '--', path)
    commits = []
    for block in log.split('@@')[1:]:
        ls = [l for l in block.splitlines() if l.strip()]
        commits.append((ls[0].split()[0], ' '.join(ls[0].split()[1:]), ls[-1]))
    prev = {}; prevhdr = None
    print(f'===== {which}: {path}')
    for h, d, fpath in commits:
        try: text = git('show', f'{h}:{fpath}')
        except subprocess.CalledProcessError: print(h, d, 'missing'); continue
        cur = parse(text, which)
        hdr = next(iter(cur.values()))[1] if cur else None
        if hdr != prevhdr: print(f'  {h} {d} header: {hdr}')
        prevhdr = hdr
        ch = [f'{p}:{prev.get(p, ("-",))[0]}->{cur[p][0]}' for p in sorted(cur) if prev.get(p, (None,))[0] != cur[p][0]]
        gone = [p for p in prev if p not in cur]
        if ch or gone: print(f'  {h} {d}  ' + ' '.join(ch) + (f' removed {gone}' if gone else ''))
        prev = cur
