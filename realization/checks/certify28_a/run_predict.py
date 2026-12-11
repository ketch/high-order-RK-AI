"""Rerun and inspect ChatGPT's predictor certificate cgpt/certify-28-30/predict.py (argument 29) WITHOUT changing its file.

The workstation copy of the repository is not a git repository, so predict.py's check `git ls-files --error-unmatch FILE`
(subprocess.run) is replaced by a check that FILE has the git blob hash of the project's index (recorded below, 2026-12-11).

usage: python3 -B run_predict.py REPO MODE
  MODE = plain     : run predict.py 29 as a script (RK_TAIL from the environment), as in cgpt/certify-28-30/run.sh
  MODE = inspect   : import it as a module, run its system once and report the structure (orders, dim U, sizes, equations,
                     which coordinates are active), then its Newton + Krawczyk steps and the 'finish' step
  MODE = controls  : negative controls (each must make the Krawczyk test or the root test fail)"""
import sys, os, hashlib, subprocess, runpy
root = os.path.abspath(sys.argv[1]); mode = sys.argv[2]
HASH = {'realization/moderate/explicit5/data/k13_A1.json': 'e4b4f189ba75e8a5e36cf89d3268d1635681941d',
        'realization/moderate/explicit4/data/pr_s31_p16_first.txt': 'b7e6f03da17cb47a1eac9b5c36debf17a5059f77',
        'realization/one_more/order16_31/methods/s31_p16_first.txt': '4ba850366a512caba1f50ff5874038044cc43fb2',
        'realization/moderate/explicit12/data/P29E_fit_1.json': '5092c29fbc2383d2e0f6c4b7785554ede770fd53'}
def blob_check(cmd, cwd=None, check=None, **k):
    assert cmd[:3] == ['git', 'ls-files', '--error-unmatch'] and len(cmd) == 4, cmd
    data = open(os.path.join(cwd, cmd[3]), 'rb').read(); h = hashlib.sha1(b'blob %d\0' % len(data)+data).hexdigest()
    assert HASH[cmd[3]] == h, (cmd[3], h); print('input', cmd[3], 'git blob hash of the index: ok', flush=True)
subprocess.run = blob_check
src = os.path.join(root, 'cgpt', 'certify-28-30', 'predict.py')
print('predict.py sha1', hashlib.sha1(open(src, 'rb').read()).hexdigest(), flush=True)
if mode == 'plain':
    sys.argv = ['predict.py', '29']; runpy.run_path(src, run_name='__main__'); sys.exit()
sys.argv = ['predict.py', '29']; sys.path.insert(0, os.path.dirname(src))
import predict as P
import numpy as np
from scipy.linalg import qr
# ---- instrumentation: record every kernel computation (sizes only) ----
LOG = []
ker0 = P.ker
def ker_logged(B):
    out = ker0(B); LOG.append((len(B), len(B[0]) if B else 0, len(out))); return out
P.ker = ker_logged
f = P.system([], first=True)
print('first evaluation: %d residual equations; %d entries in the coordinate vector' % (len(f), len(P.initial)))
# reconstruct the per-stage structure from the log: per stage 'lower' kernel U, then for free stages the kernel B
print('kernel computations (rows, columns, kernel dimension):', LOG)
print('stages of k13_A1.json (order, node):', [(h, y.str(12)) for h, y, ref in P.st])
names = []
for k, (h, y, ref) in enumerate(P.st[:len(P.st)-P.count]):
    pass
print('count (top rows) =', P.count, ' K =', P.K, ' q =', P.q)
_, D = P.jac(P.system, P.initial)
M = np.array([[P.scalar(z) for z in r] for r in D])
sv = np.linalg.svd(M, compute_uv=False); print('Jacobian %d x %d at the start, singular values (float):' % M.shape, ' '.join('%.2e' % s for s in sv))
a = list(map(int, qr(M, pivoting=True, mode='economic')[2][:len(f)])); print('active columns (zero based):', a)
print('values of the coordinates (zero based index: value):')
for i, t in enumerate(P.initial): print('   %2d %s %s' % (i, 'active' if i in a else 'fixed ', t.str(25)))
def expand(w):
    full = P.initial[:]
    for i, z in zip(a, w): full[i] = z
    return full
center = P.newton(lambda w: P.system(expand(w)), [P.initial[i] for i in a], 4)
aux = []; P.system(expand(center), record=aux); n = len(center)
def lifted(v): return P.system(expand(v[:n]), uncertain=True, lift=v[n:])
start = center+[P.mid(z) for z in aux]
if mode == 'inspect':
    box = P.krawczyk(lifted, start, '1e-85')
    print('lifted system: %d unknowns (%d active + %d moments)' % (len(start), n, len(aux)))
    LOG.clear(); P.system(expand(box[:n]), uncertain=True, finish=True, lift=box[n:]); print('kernel computations in the finish step:', LOG)
    sys.exit()
# ---- negative controls ----
eps = P.R('1e-40')
def attempt(name, fn):
    try: fn(); print('CONTROL %s: PASSED (the certificate holds)' % name, flush=True)
    except (ArithmeticError, AssertionError, ZeroDivisionError) as e: print('CONTROL %s: rejected (%s: %s)' % (name, type(e).__name__, e), flush=True)
attempt('unchanged', lambda: P.krawczyk(lifted, start, '1e-85'))
for i in (0, 3, 6):
    attempt('active coordinate %d of the center + 1e-40' % i, lambda: P.krawczyk(lifted, start[:i]+[start[i]+eps]+start[i+1:], '1e-85'))
for i in (20, 100):
    attempt('lifted moment %d of the center + 1e-40' % i, lambda: P.krawczyk(lifted, start[:i]+[start[i]+eps]+start[i+1:], '1e-85'))
fixed = [i for i in range(len(P.initial)) if i not in a]
for i in (fixed[0], 12, 16):
    def run_fixed(i=i):
        old = P.initial[i]; P.initial[i] = old+eps
        try: P.krawczyk(lifted, start, '1e-85')
        finally: P.initial[i] = old
    attempt('fixed coordinate %d + 1e-40 (center not recomputed)' % i, run_fixed)
sys0 = P.system
for k in (0, 3, 6):
    def pert(v, k=k, **kw):
        out = sys0(v, **kw); out[k] = out[k]+eps; return out
    def run_eq(k=k, pert=pert):
        P.system = pert
        try: P.krawczyk(lambda v: P.system(expand(v[:n]), uncertain=True, lift=v[n:]), start, '1e-85')
        finally: P.system = sys0
    attempt('1e-40 added to residual equation %d of 7' % k, run_eq)
