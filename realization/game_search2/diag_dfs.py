"""Diagnostic of NOTES.md Section 2: depth-first replay of the order-20 template at k = 8; every candidate must keep the
record dims and generic-rank signature (PLAY_SIG of play.py). usage: python diag_dfs.py p20k8.json 8 20 SEED"""
"""DFS over template moves; candidates must match the record's dims and generic-rank signature."""
import json, numpy as np, sys
from env import State, P
from env2 import special_nodes2, constraint_rows
from tplay import moves_from_template
from linalg import rank
pl = json.load(open(sys.argv[1])); k=int(sys.argv[2]); nst=int(sys.argv[3]); seed=int(sys.argv[4])
sigs = pl['info'][-1]['signatures']
mv, hh = moves_from_template(pl['h'], pl['cls'], nst, k)
rng = np.random.default_rng(seed)
rec = [inf['u'] for inf in pl['info'][:-1]]
def sig(S):
    yr = int(rng.integers(2,P)); out={}
    for H in range(1,k+1):
        for Lc in range(H+1):
            out[f"{H},{Lc}"] = rank(constraint_rows(S, yr, 1, H, Lc, True).copy()) if constraint_rows(S, yr, 1, H, Lc, True).shape[0] else 0
    return out
def diff(a,b): return [key for key in a if a[key]!=b[key]]
S0 = State(k, rng)
print('start sig diff', diff(sig(S0), sigs[0]))
best_depth=[0]
def dfs(S, nodes, step):
    if step == len(mv):
        print('REACHED END', S.n, S.done(), S.dims()); return True
    typ,c,m,H,stg = mv[step]
    target = rec[stg[-1]][:k+1]; tsig = sigs[stg[-1]]
    cands=[]
    if typ=="rep": cands=[("rep",nodes[c],Lc) for Lc in (range(H+1) if m==1 else [0])]
    else:
        for Lc in (range(H+1) if m==1 else [0]):
            ys, deg, r0 = special_nodes2(S, m, H, Lc)
            cands += [("spec%d"%Lc, y, Lc2) for y in ys for Lc2 in (range(H+1) if m==1 else [0])]
        cands += [("fresh", int(rng.integers(2,P)), Lc) for _ in range(2) for Lc in (range(H+1) if m==1 else [0])]
    seen={}
    for kind,y,Lc in cands:
        for _ in range(2):
            T = S.chain(y,m,H,Lc)
            if T is None: break
            dd = T.dims()
            if list(dd)!=list(target[:k+1]): 
                seen.setdefault(('dims',kind,Lc),0); continue
            dsg = diff(sig(T), tsig)
            key=(kind,Lc,tuple(dsg[:3]))
            seen[key]=seen.get(key,0)+1
            if not dsg:
                if step+1 > best_depth[0]: best_depth[0]=step+1; print('  depth', step+1, 'via', kind, Lc, flush=True)
                nd=dict(nodes); nd[c]=y
                if dfs(T, nd, step+1): return True
                break
    if step >= best_depth[0]-1:
        print(f'  step {step} {mv[step][:4]} dead end; candidates: {seen}', flush=True)
    return False
dfs(S0, {pl['cls'][0]:0}, 0)
