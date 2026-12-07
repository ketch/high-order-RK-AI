"""For the k where the count in layers_opt.py is too optimistic (the functionals are dependent): try the other sequences with the least count.
Changes sequences.json. Usage: python3 repair_sequences.py TAIL"""
import json,sys
from tools import *
from layers_opt import opt,BASES
seq=json.load(open('sequences.json'))
def works(key,vs,e):
    s=System(base(key),BASES[key][0],BASES[key][1]+sum(v-f for f,v in vs),seed=e+1)
    for f,v in vs:
        if s.f!=f: return False
        s.add_layer(v,e)
    return s.f==e
for key in list(seq):
    n,b,vs=seq[key]; e=int(key.rstrip('b'))
    if e<6 or key.endswith('b') and e>=14: continue
    if works(b,vs,e): continue
    alt=[]; opt(e,int(sys.argv[1]),alt=alt); ok=None
    for i,(c,h) in enumerate(alt):
        assert c==n
        try:
            if works(h[0],h[1:],e): ok=h; break
        except AssertionError as x: continue              # z_s = 0: the new functional was already available
    print(key,"count",n,"alternatives",len(alt),"->",None if ok is None else (i,ok[0],ok[-6:]),flush=True)
    if ok:
        for q in (key,f'{e}b') if e>=14 else (key,): seq[q]=(n,ok[0],ok[1:])
json.dump(seq,open('sequences.json','w'))
