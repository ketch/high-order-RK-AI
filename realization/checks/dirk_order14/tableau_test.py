"""Direct test of the decimal tableau: all words w of length <= L, residual b w(A,C)1 - <w(J,t)1>, integer fixed point arithmetic with 600 bits. usage: tableau_test.py FILE"""
import sys
from fractions import Fraction
Q=600; n=0; a={}; b={}
for l in open(sys.argv[1]):
    q=l.split()
    if not q or q[0]=='#': continue
    if q[0]=='a': a[int(q[1]),int(q[2])]=Fraction(q[3])
    elif q[0]=='b': b[int(q[1])]=Fraction(q[2])
    else: raise ValueError(l)
n=max(b); assert sorted(b)==list(range(1,n+1)) and all(i>=j for i,j in a),'not lower triangular'
fx=lambda x:(x.numerator<<Q)//x.denominator
A=[[fx(a.get((i,j),Fraction(0))) for j in range(1,i+1)] for i in range(1,n+1)]; w=[fx(b[i]) for i in range(1,n+1)]; c=[sum(r) for r in A]
L=14; mx=[0]*(L+1); bad=[0]*(L+1); cnt=[0]*(L+1)
def rec(x,co,deg,l):      # column x, polynomial co*t^deg
    r=(sum(p*q for p,q in zip(w,x))>>Q)-fx(co/(deg+1)); v=abs(r)/2**Q if abs(r)<2**Q else 1.0*(abs(r)>>Q); mx[l]=max(mx[l],v); cnt[l]+=1; bad[l]+=v>1e-70
    if l==L: return
    rec([sum(p*q for p,q in zip(R,x))>>Q for R in A],co/(deg+1),deg+1,l+1); rec([p*q>>Q for p,q in zip(c,x)],co,deg+1,l+1)
rec([1<<Q]*n,Fraction(1),0,0)
print('stages',n,' zero diagonal entries',[i+1 for i in range(n) if A[i][i]==0],' max|a| %.3g  max|b| %.3g'%(max(abs(x) for r in A for x in r)/2**Q,max(abs(x) for x in w)/2**Q))
for l in range(L+1): print('length %2d: %5d words, %5d with |residual| > 1e-70, largest %.2e'%(l,cnt[l],bad[l],mx[l]))
cs=sorted(x/2**Q for x in c); print('nodes',['%.5f'%(x/2**Q) for x in c],'smallest distance %.4f'%min(y-x for x,y in zip(cs,cs[1:])))
