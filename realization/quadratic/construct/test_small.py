"""Small systems, their compression, and methods obtained by joining them. python3 test_small.py"""
from tools import *
print("prime",P)
S={0:base('one')}; KEY={3:'butcher@3',4:'cv@4',5:'stepanov@5'}
for e in (3,4,5):
    S[e]=base(KEY[e]); print("base",e,"stages",len(S[e]),"(dim E_j, admissible):",profile(S[e],e+2))
S[1]=compress(S[3],1); S[2]=compress(S[3],2); print("sizes",{e:len(S[e]) for e in sorted(S)})
for e in range(6):
    for e2 in (e,e-1):
        if e2<0: continue
        A,b,k=join(S[e],e,S[e2],e2); print(f"join {e},{e2}: order {k+1} with {len(A)} stages ({len(S[e])}+{len(S[e2])}, rest auxiliary); conditions up to order {k+1}: {check_order(A,b,k)}; order {k+2}: {check_order(A,b,k+1)}")
