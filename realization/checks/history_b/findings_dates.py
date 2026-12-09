"""For each numbered item of FINDINGS.md: author date of the first commit containing it, and of every commit
in which its first line (heading) changed. Usage: python3 -I findings_dates.py <repo>"""
import re, subprocess, sys
repo = sys.argv[1]
def git(*a):
    return subprocess.run(['git', '-C', repo, *a], capture_output=True, text=True, check=True).stdout
commits = [l.split(' ', 1) for l in git('log', '--reverse', '--format=%h %ad', '--date=format:%Y-%m-%d %H:%M %z', '--', 'FINDINGS.md').splitlines()]
first = {}; heads = {}
for h, d in commits:
    text = git('show', f'{h}:FINDINGS.md')
    for m in re.finditer(r'^(\d+)\. (.*)$', text, re.M):
        n = int(m.group(1)); hd = m.group(2)[:150]
        if n not in first:
            first[n] = (h, d); heads[n] = [(h, d, hd)]
        elif heads[n][-1][2] != hd:
            heads[n].append((h, d, hd))
for n in sorted(first):
    for i, (h, d, hd) in enumerate(heads[n]):
        print(f'{n:3d} {"FIRST" if i == 0 else "  chg"} {h} {d} | {hd}')
