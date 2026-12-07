"""Builds the method behind every entry of count_table.py (orders 4..60) and tests all its caterpillar conditions. python3 check_table.py"""
from check_family import *
from count_table import N,F,G
S={};S2={}
for p in range(4,61):
    e=min((F(e)+G(p-2-e),abs(2*e-p+2),e) for e in range(p-1) if max(e,p-2-e)<=30)[2]; e2=p-2-e
    if e not in S: S[e]=system(e)
    if e2 not in S2: S2[e2]=system(e2,'b')
    A,b,k=join(S[e],e,S2[e2],e2); assert k==p-1 and len(A)==N(p) and check_order(A,b,k) and not check_order(A,b,k+1)
    print(f"order {p}: {len(A)} stages = {len(S[e])}+{len(S2[e2])} (e={e}, e'={e2}): all conditions hold, order {p+1} fails",flush=True)
