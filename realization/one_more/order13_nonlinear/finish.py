"""Newton in high precision from a double-precision zero, tableau, test of all trees.  usage: finish.py OUT DIGITS FIX C0 Y1..Y11   (FIX: index of the parameter kept at its given decimal value)"""
import sys
from hp13 import *
out=sys.argv[1]; D=int(sys.argv[2]); fix=int(sys.argv[3]); mp.dps=D+45; C0=mpf(sys.argv[4]); Y=arr([mpf(x) for x in sys.argv[5:16]])
Y,C=newton(Y,C0,fix,D+15); mp.dps=D+40; E=evaluate(Y,C); print('all reduced equations',[mp.nstr(v,2) for v in E['e']]); A,b,c=tableau(E)
print('row sums',mp.nstr(max(abs(A[i].sum()-c[i]) for i in range(22)),3)); print('c',[mp.nstr(v,8) for v in c]); print('b',[mp.nstr(v,6) for v in b]); print('max|a|',mp.nstr(max(abs(v) for v in A.ravel()),8))
write(out,A,b,D,'# explicit Runge-Kutta method, 22 stages, order 13 (all rooted trees)\n# reduced parameters (p,q,a,r10,r11,s11,c6p,c9p,r2,r3,rs): %s\n# C = %s\n'%(' '.join(mp.nstr(v,D) for v in Y),mp.nstr(C,D)))
mp.dps=50; A=A*mpf(1); b=b*mpf(1)
for r in trees(A,b,int(sys.argv[16]) if len(sys.argv)>16 else 11): print('order %d trees %d failing %d max %s'%r,flush=True)
