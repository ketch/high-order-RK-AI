"""table2_own.py: N_dir, N_pre, N_best (Diagnostic 2 table of constants_diag/NOTES.md 2.2) recomputed from the d-sequences that
verify_sys.py recomputed and matched (logs/verify_res2.log, logs/verify_gs2.log: only systems that passed every check are used),
and compared with the table in NOTES.md (parsed from the markdown).  N_pipe from pipe_counts.json (checked separately)."""
import json, glob, os, re
ok = {}
for lg in ('logs/verify_res2.log', 'logs/verify_gs2.log'):
    for l in open(lg):
        r = json.loads(l)
        if r['lower'] and r['Aeta_eq_Ceta'] and r['dimE_eq_n'] and r['admissible'] and r['d_matches'] and r['stages_matches']: ok[r['file']] = r
runs = []
for D in ('../../game_search2/res', '../../constants_diag/res2'):
    for fn in sorted(glob.glob(D + '/w*.json')):
        b = os.path.basename(fn)
        if b not in ok: continue
        d = json.load(open(fn)); runs.append((b, d['k'], d['stages'], d['d']))
Ndir, Npre = {}, {}
for b, K, n, d in runs:
    Ndir[K] = min(Ndir.get(K, 10**9), n)
    for k in range(8, K + 1): Npre[k] = min(Npre.get(k, 10**9), d[k] + k + 1)
pipe = {int(k): v for k, v in json.load(open('../../constants_diag/pipe_counts.json'))['counts'].items()}
notes = {}
for l in open('../../constants_diag/NOTES.md'):
    m = re.match(r'\| (\d+) \| ([^|]+) \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| (-?\d+) \|', l)
    if m: notes[int(m.group(1))] = (m.group(2).strip(), int(m.group(3)), int(m.group(4)), int(m.group(5)), int(m.group(7)))
print('k  N_dir  N_pre  N_best  N_pipe  diff | NOTES: N_dir N_pre N_best N_pipe diff | agree')
for k in sorted(Npre):
    nb = min(Ndir.get(k, 10**9), Npre[k]); nd = Ndir.get(k, '-')
    nt = notes.get(k)
    agree = nt is not None and (nt[1], nt[2], nt[3], nt[4]) == (Npre[k], nb, pipe[k][0], pipe[k][0] - nb) and (nt[0].split()[0] == str(nd))
    print(k, nd, Npre[k], nb, pipe[k][0], pipe[k][0] - nb, '|', nt, '|', agree)
