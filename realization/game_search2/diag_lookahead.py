"""Diagnostic of NOTES.md Section 2 (logs/dbg5.log): replay of the order-20 template at k = 8 up to stage 10, then for
each earlier step (node or functional on a line as a parameter) the degree of the obstruction of stage 11 (Lc = 6)
and the number of its roots modulo P. usage: python diag_lookahead.py SEED DEG  (needs p20k8.json from
PLAY_SIG=20 python play.py s20_47_a.txt 20 8 100 p20k8.json)"""
import json, numpy as np, sys
from env import State, P
from tplay import moves_from_template
from la import apply_choice, param_scan, obstruction
pl = json.load(open('p20k8.json')); k=8
mv, hh = moves_from_template(pl['h'], pl['cls'], 20, k)
rng = np.random.default_rng(int(sys.argv[1]))
rec = [inf['u'] for inf in pl['info'][:-1]]
S = State(k, rng); nodes={pl['cls'][0]:0}
states=[S]; nodelist=[dict(nodes)]; choices=[]
for step in range(7):
    typ,c,m,H,stg = mv[step]; target = rec[stg[-1]][:k+1]
    found=None
    kinds = ['rep'] if typ=='rep' else ['spec','fresh','fresh','fresh']
    for kind in kinds:
        for Lc in (range(H+1) if m==1 else [0]):
            y = int(rng.integers(2,P)) if kind=='fresh' else None
            yy = y if kind=='fresh' else (nodes.get(c) if kind=='rep' else (S.special_nodes(m,H) or [None])[0])
            if yy is None: continue
            f = S.chain_space(yy,m,H,Lc).shape[0]
            if f==0: continue
            ch = dict(kind=kind, y=y, cls=c, m=m, H=H, Lc=Lc, coef=[int(v) for v in rng.integers(1,P,size=f)], coef1=[int(v) for v in rng.integers(1,P,size=f)])
            T, yv = apply_choice(S, ch, nodes)
            if T is not None and list(T.dims())==list(target):
                found=(T,yv,ch); break
        if found: break
    assert found, step
    S, yv, ch = found; nodes[c]=yv; choices.append(ch); states.append(S); nodelist.append(dict(nodes))
    print('step', step, ch['kind'], 'Lc', ch['Lc'], 'f', len(ch['coef']), S.dims(), flush=True)
# obstruction for step 7: single stage order 7 with Lc=6
for i0 in range(6, -1, -1):
    for param in ('func', 'node'):
        ch = choices[i0]
        if param=='node' and ch['kind']!='fresh': continue
        if param=='func' and len(ch['coef'])<2: continue
        r = param_scan(states[i0], nodelist[i0], choices, i0, param, 7, 6, rng, deg=int(sys.argv[2]))
        print('param at step', i0, param, '->', r[0], 'roots', len(r[1]), flush=True)
