"""Rerun ChatGPT's certificate of the 47-stage predictor k13_A1 (cgpt/certify-28-30/predict.py, argument 29) WITHOUT changing it,
and write its certified enclosures to a json file: for each of the 10 stages of k13_A1.json its order, node and functional
(moments f(1), ..., f(s^h)), and the first four marks. The fifth mark is not taken from here (pred28.py computes it itself).

The program predict.py is imported as a module; its main block is repeated here line by line (same calls, same arguments).
The only change is that its check "the input file is tracked by git" (git ls-files) is replaced by a check that the file
has the git blob hash recorded below (taken from the project's git index, 2026-12-11), because the copy of the repository
on the workstation is not a git repository.

usage: python3 -B cgpt_pred_dump.py REPO_COPY OUT.json        (BALLC must point to ballc.so)"""
import sys, os, json, hashlib, subprocess
root = os.path.abspath(sys.argv[1]); out = sys.argv[2]
HASH = {'realization/moderate/explicit5/data/k13_A1.json': 'e4b4f189ba75e8a5e36cf89d3268d1635681941d',
        'realization/moderate/explicit4/data/pr_s31_p16_first.txt': 'b7e6f03da17cb47a1eac9b5c36debf17a5059f77',
        'realization/one_more/order16_31/methods/s31_p16_first.txt': '4ba850366a512caba1f50ff5874038044cc43fb2'}
def blob_check(cmd, cwd=None, check=None, **k):
    assert cmd[:3] == ['git', 'ls-files', '--error-unmatch'] and len(cmd) == 4, cmd
    data = open(os.path.join(cwd, cmd[3]), 'rb').read(); h = hashlib.sha1(b'blob %d\0' % len(data)+data).hexdigest()
    assert HASH[cmd[3]] == h, (cmd[3], h); print('input', cmd[3], 'has the git blob hash of the index:', h, flush=True)
subprocess.run = blob_check
sys.argv = ['predict.py', '29']
sys.path.insert(0, os.path.join(root, 'cgpt', 'certify-28-30'))
import predict as P
assert os.path.samefile(str(P.root), root)
import numpy as np
from scipy.linalg import qr
# ---- the main block of predict.py, unchanged ----
f = P.system([], first=True)
print("starting residual", P.small(P.biggest(f)), flush=True)
_, D = P.jac(P.system, P.initial)
a = qr(np.array([[P.scalar(z) for z in r] for r in D]), pivoting=True, mode="economic")[2][:len(f)]
a = list(map(int, a))
def expand(w):
    full = P.initial[:]
    for i, z in zip(a, w): full[i] = z
    return full
print("active columns (zero based)", a, flush=True)
center = P.newton(lambda w: P.system(expand(w)), [P.initial[i] for i in a], 4)
aux = []
P.system(expand(center), record=aux)
n = len(center)
def lifted(v): return P.system(expand(v[:n]), uncertain=True, lift=v[n:])
start = center+[P.mid(z) for z in aux]
box = P.krawczyk(lifted, start, "1e-85" if P.shared else "1e-54")
# ---- end of the main block (its 'finish' step only prints the fifth mark; pred28.py recomputes that mark) ----
# a second Krawczyk test on a much smaller box around the same center (inside the first box, so the same zero): tighter enclosures
box = P.krawczyk(lifted, start, "1e-400")
v = expand(box[:n]); lift = box[n:]; st = P.st; cnt = P.count; assert P.shared and cnt == 4 and len(st) == 10
# positions of the nodes of the free stages in the coordinate vector: the entries of 'initial' that are the stored nodes
def same(x, y): return P.mid(x).str(60, False) == P.mid(y).str(60, False)
pos = [];
for k, (h, yref, ref) in enumerate(st[:len(st)-cnt]):
    hit = [i for i, t in enumerate(P.initial[:-2*cnt]) if same(t, yref)]; assert len(hit) == 1, (k, hit); pos.append(hit[0])
x = v[-2*cnt:-cnt]; ylast = v[-cnt:]
nodes = [v[i] for i in pos]+[ylast[k-(len(st)-cnt)] for k in range(len(st)-cnt, len(st))]
nodes[-1] = x[0]                      # predict.py: 'if shared and k==len(st)-1: y=x[0]'
stages = []; off = 0
for k, (h, yref, ref) in enumerate(st):
    stages.append([h, nodes[k], lift[off:off+h+1]]); off += h+1
assert off == len(lift)
def enc(t):
    """(midpoint string, radius) such that [string +- radius] contains the ball t (radius covers the printing, rounded up)"""
    t = P.R(t); s = t.mid().str(1250, False); e = (abs(P.R(s)-t.mid())+t.rad()).mag()*P.R('1.001'); return [s, e.mag().str(5, False)]
res = {'source': 'cgpt/certify-28-30/predict.py 29, Krawczyk box of the lifted system; nodes and functionals of the 10 stages of k13_A1, first four marks',
       'stages': [[h, enc(y), [enc(t) for t in f]] for h, y, f in stages], 'marks4': [enc(t) for t in x],
       'max_radius': P.small(P.biggest([P.R(t).rad() for t in list(v)+list(lift)]))}
json.dump(res, open(out, 'w')); print('written', out, '; largest radius of the dumped balls', res['max_radius'])
for k, (h, y, f) in enumerate(stages): print('  stage %d: order %d node %s, max distance of the functional to k13_A1.json %s' % (k+1, h, y.str(20), P.small(P.biggest([t-P.R(r) for t, r in zip(f, st[k][2])]))))
print('  marks:', [t.str(25) for t in x])
