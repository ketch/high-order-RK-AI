"""coefficients of f*(c_j), j = 9..14, in the columns t, ct, c^2t, y, cy, w (w = J^2F at the nodes), at the stored decimals [N]"""
import sys; sys.path.insert(0, '.')
from stages import *
N=29; A=[[Fr(0)]*N for _ in range(N)]
for l in open(sys.argv[1]):
    w=l.split()
    if w[0]=='a': A[int(w[1])-1][int(w[2])-1]=Fr(w[3])
c=[num(sum(r)) for r in A]; p=[ZERO,UNIT]
for x in c[8:13]: p=T_(p,x)
F=integ(p); JF=integ(F); W=integ(JF); P6=[F,up(F),up(up(F)),JF,up(JF),W]; n=c[8:14]
S=solve([[value(f,x) for f in P6] for x in n],[[value(FSTAR,x)] for x in n]); s=[max(abs(float(value(f,x))) for x in n) for f in P6]
print('coefficients times size of the column:',['%.3e'%(float(a[0])*b) for a,b in zip(S,s)],'f* at the nodes',['%.2e'%float(value(FSTAR,x)) for x in n])
