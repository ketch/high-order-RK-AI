#!/usr/bin/env python3
"""rerun.py CORE LISTFILE: LISTFILE has lines 'path_of_ms<TAB>path_of_old_output(or ->)'. Runs the fixed msolve on a copy
of each input (single thread, 16 GB scope, 1800 s limit); writes rerun/<tag>.out and appends a line to rerun_results_CORE.tsv:
tag, old_status, new_status, same?, seconds."""
import sys, os, subprocess, time, hashlib
core, lst = sys.argv[1], sys.argv[2]
MS = os.path.expanduser('~/rk_msolve/inst/bin/msolve')
os.makedirs('rerun', exist_ok=True)
def status(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0: return 'NO_OUTPUT', ''
    s = open(path, errors='replace').read()
    body = '\n'.join(l for l in s.splitlines() if not l.startswith('#'))
    toks = s.split()
    if toks and toks[-1].startswith('[1]'):
        return 'EMPTY([1])', body
    n = s.split('length of basis:')[1].split()[0] if 'length of basis:' in s else '?'
    return 'NONEMPTY(%s elements)' % n, body
res = open('rerun_results_%s.tsv' % core, 'a')
for line in open(lst):
    src, old = (line.rstrip('\n').split('\t') + ['-'])[:2]
    tag = src.strip('/').replace('/', '_')[-70:]
    cp = 'rerun/%s.ms' % tag; out = 'rerun/%s.out' % tag
    subprocess.run(['cp', src, cp], check=True)
    if os.path.exists(out): os.remove(out)
    t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS='1')
    r = subprocess.run(['timeout', '1800', 'systemd-run', '--user', '--scope', '-q', '-p', 'MemoryMax=16G', '-p', 'MemorySwapMax=0',
                        'taskset', '-c', core, MS, '-g', '2', '-t', '1', '-f', cp, '-o', out],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True, env=env)
    dt = time.time() - t0
    os_, ob = status(old); ns, nb = status(out)
    if r.returncode != 0: ns = 'EXIT_%d(%s)' % (r.returncode, ns)
    same = 'SAME' if (os_ == ns and ob == nb) else ('SAME_CLASS_DIFF_BASIS' if os_ == ns else 'CHANGED')
    print('\t'.join([src, os_, ns, same, '%.0f' % dt]), file=res, flush=True)
print('DONE', file=res, flush=True)
