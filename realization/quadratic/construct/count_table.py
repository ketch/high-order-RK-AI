"""Table of stage counts; formula of Theorem 1 and the best sequences. python3 count_table.py"""
import json
from layers_opt import pipeline,T
seq=json.load(open('sequences.json')); F=lambda e:seq[str(e)][0]; G=lambda e:seq[f'{e}b'][0]
def N(p): return min(F(e)+G(p-2-e) for e in range(0,p-1) if max(e,p-2-e)<=30)
for p in list(range(4,21))+[22,24,26,28,30,35,40,45,50,55,60]: print(p,"joined",N(p),"(p^2-2p+8)/4",(p*p-2*p+8)/4 if p%2==0 else '-',"Euler",T(p-1)+1,"N/p^1.5 %.3f"%(N(p)/p**1.5))
assert all(N(p)<(p*p-2*p+8)/4 for p in range(8,62,2))
for p in (100,200,1000,5000):
    print(p,"joined plain pipelines (Theorem 1)",2*pipeline(p//2-1),"ratio %.4f"%(2*pipeline(p//2-1)/p**1.5),"(p^2-2p+8)/4",(p*p-2*p+8)//4)
