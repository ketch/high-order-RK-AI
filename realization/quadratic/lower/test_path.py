"""Builds the system given by the steps found by count.py for degree k and checks it from the definitions. Usage: python3 test_path.py k"""
import sys,io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import count
from build import build; from verify import admissible
k=int(sys.argv[1]); plan=[(a,[list(range(h,0,-1))] if h else [[1]]*(e+1)) for e,a,h in count.path(k)]
A,K=build(plan); out,_,_=admissible(A,K+1); print("k",K,"stages",len(A),"formula",count.n[k],"admissible at k",out[K][1],"at k+1",out[K+1][1]); assert K==k and out[k][1]
