"""Negative controls: beyond the ranges of Theorems 1 and E the order is lost. Run with python3 -O negative.py (the range assertions are then off)."""
from theorem_test import *
from series import series_order
assert False, "run with -O"
for q in (1,2,3):
    for K in (2*q+1,2*q+2):
        s=NL(300,1)
        for a,b in Dplain(q)[1]:
            s.q=a
            for _ in range(a): x=s.rnd.randrange(1,P); s.stage(x,a,powers(x,a+1))
            pipeline(s,a,b)
        s.q=q
        for _ in range(q): x=s.rnd.randrange(1,P); s.stage(x,q,powers(x,q+1))
        pipeline(s,q,K); print("q",q,"K",K,"failing trees, dense order K+1 =",K+1,":",test_dense(s.matrix(),s.dense(K),K+1),flush=True)
for n in (2,3,4):
    for e in (n,n+1):
        s=first(n,0); A,b,p=endpoint(s,n,[0],0,second(e),0); print("n",n,"e",e,"expected order n+e+2 =",p,"series order",series_order(A,b,p),flush=True)
