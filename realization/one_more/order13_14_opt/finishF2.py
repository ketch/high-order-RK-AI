"""Order 14, right end F2: optimize c_2/c_4 and the mixings of (4,5), (6,7) for log10 C15 (max|a| may not grow), round them to 3 decimals, write the tableau with 110 digits.
finishF2.py ZEROS INDEX U OUT [swap]     (the zero of linear solution INDEX whose first parameter u is closest to U; swap: stages 2', 3' exchanged)"""
import sys
from evalF2 import *
from fractions import Fraction as Fr
src=open(D_+'/eval14.py').read(); exec(src[src.index('def move('):src.index("if __name__")])
w=min((l.split() for l in open(sys.argv[1]) if l.split()[1]==sys.argv[2]),key=lambda w:abs(float(w[2])-float(sys.argv[3]))); h=w[2:6]
if 'swap' in sys.argv: h=[h[1],h[0]]+h[2:]
Y,q,S,r,e=refine(w[6:15],h,30); t10,th,res=mixings(q,S); A,b=tomat(*tableau(Y,q,t10,th)[:2]); print('start   ',line(A,b,14),flush=True)
p=[Fr(round(float(v)*1000),1000) for v in optimize(A,b,14,float(abs(A).max()),150)]; M,_=move(A,b,*map(float,p)); print('optimized',line(M,b,14),flush=True)
Y,q,S,r,e=refine(w[6:15],h,125); t10,th,res=mixings(q,S); al,t1,t2=(mpf(v.numerator)/v.denominator for v in p); print('residuals: linear %s, four equations %s, S_12 and S_22 %s'%tuple(mp.nstr(v,3) for v in (r,e,res)))
A,b,c=tableau(Y,q,t10,th,al); n=25; A=[list(x)+[mpf(0)]*(n-len(x)) for x in A]
for i,j,t in ((4,3,t1),(6,5,t2)):
    A[i]=[(1-t)*x+t*y for x,y in zip(A[i],A[j])]
    for k in range(n): x=A[k][i]/(1-t); A[k][j]-=t*x; A[k][i]=x
assert max(abs(A[i][j]) for i in range(n) for j in range(i,n))<mpf(10)**-100
B.write(sys.argv[4],[A[i][:i] for i in range(n)],b,['explicit, 25 stages, order 14 (numerical, no certificate); right end F2, linear solution '+w[1],'c_2/c_4 = %s, mixing (4,5) %s, mixing (6,7) %s'%tuple(p),'(m,c,w3,w0,wp,w1,w2,d,k) = '+' '.join(mp.nstr(v,40) for v in Y),"(u,v,x6',x9',mixing 10' 11',mixing 4' 5') = "+' '.join(mp.nstr(v,40) for v in list(q)+[t10,th])],110)
