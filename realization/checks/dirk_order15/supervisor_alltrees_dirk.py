"""All rooted trees through order p (+1), from scratch. Trees as sorted tuples of children ids. Integers scaled by 10^D, c not used: A applied to 1."""
import sys
from fractions import Fraction as F
f,n,p=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); D=130; S=10**D
A=[[0]*n for _ in range(n)]; b=[0]*n
for l in open(f):
    w=l.split()
    if not w or w[0][0]=='#': continue
    if w[0]=='a':
        i,j=int(w[1])-1,int(w[2])-1; assert 0<=j<=i<n; A[i][j]=round(F(w[3])*S)
    elif w[0]=='b': b[int(w[1])-1]=round(F(w[2])*S)
    elif w[0]=='c': pass
    else: raise SystemExit(l)
rd=lambda x:(x+S//2)//S
# each tree: (order, gamma, A*phi) ; forests built by nondecreasing tree index
T=[]; by=[0]*(p+3); start=[0]
def forests(m,maxidx):
    """all multisets of trees with total order m, indices <= maxidx, yielding (prod gamma, product vector)"""
    if m==0: yield 1,[S]*n; return
    for i in range(maxidx,-1,-1):
        o,g,v=T[i]
        if o>m: continue
        for gg,x in forests(m-o,i): yield gg*g,[rd(a*c) for a,c in zip(x,v)]
worst=0
for q in range(1,p+2):
    new=[]; w=F(0); cnt=0
    for gg,x in forests(q-1,len(T)-1):
        cnt+=1; val=F(sum(a*c for a,c in zip(b,x)),S*S)*gg*q-1; w=max(w,abs(val))
        if q<=p-0: new.append((q,gg*q,[rd(sum(a*c for a,c in zip(A[i][:i+1],x[:i+1]))) for i in range(n)]))
        if q==p+1 and cnt>=3000: break
    T+=new; print('order',q,'trees',cnt,'max |gamma b.Phi-1| = %.1e'%float(w),flush=True)
print('max|a| %.5g'%max(abs(x)/S for r in A for x in r),'max|b| %.4g'%max(abs(x)/S for x in b)); c=[sum(r)/S for r in A]; print('nodes',['%.6f'%x for x in c]); print('b',['%.4g'%(x/S) for x in b])
