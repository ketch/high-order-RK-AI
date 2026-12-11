# Checker B: compare the d-sequences of logs/p<p>.log (spans_b.py) with the table of
# realization/end_profiles/NOTES.md, and list the rank gaps and admissibility residuals.
# Usage: python summarize_b.py LOGDIR NOTES.md
import sys
import re
import glob

logdir, notes = sys.argv[1], sys.argv[2]
tab = {}
for line in open(notes):
    m = re.match(r'\|\s*(\d+)\s*\|\s*(\d+)\s*\|([\d ]+)\|([\d ]+)\|', line)
    if m:
        tab[int(m.group(1))] = (int(m.group(2)), m.group(3).split(), m.group(4).split())

print('p  n  start(agree)  finish(agree)  min kept / max rejected sv (k<=p/2, both ends)  max adm residual  dual bound = direct (finish, start)')
for fn in sorted(glob.glob(logdir + '/p[0-9]*.log'), key=lambda f: int(re.findall(r'p(\d+)', f.split('/')[-1])[0])):
    if '_' in fn.split('/')[-1]:
        continue
    txt = open(fn).read()
    if 'd-sequence' not in txt:
        print(fn, 'incomplete'); continue
    p = int(re.search(r'p = (\d+)', txt).group(1)); n = int(re.search(r'n = (\d+)', txt).group(1))
    seqs = re.findall(r'd-sequence \(k=1..\): ([\d ]+)', txt)
    st, fi = seqs[0].split(), seqs[1].split()
    kept = [float(x) for x in re.findall(r'kept>=\s*([-\d.e+]+)', txt.split('== dual')[0])]
    rej = [float(x) for x in re.findall(r'rej<=\s*([-\d.e+]+)', txt.split('== dual')[0])]
    adm = [float(x) for x in re.findall(r'adm=([-\d.e+]+)', txt)]
    duals = txt.split('== dual')[1:]
    agree = []
    for part in duals:
        rows = re.findall(r'bound d_k<=\s*(\d+)\s+direct d_k=\s*(\d+)', part)
        agree.append(all(a == b for a, b in rows))
    ref = tab.get(p)
    a1 = ref and ref[1] == st and ref[0] == n
    a2 = ref and ref[2] == fi
    print(f'{p:2d} {n:3d}  {" ".join(st)} ({a1})  {" ".join(fi)} ({a2})  {min(kept):.2e} / {max(rej):.2e}  {max(adm):.1e}  {agree}')
