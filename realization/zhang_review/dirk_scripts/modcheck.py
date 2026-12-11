import json,sys
sys.path.insert(0,'.')
from ranks import trees
d=json.load(open(sys.argv[1])); P=int(d.get('field') or d.get('prime') or d.get('p')); p=int(sys.argv[2])
def cv(x):
    from fractions import Fraction
    f=Fraction(str(x)); return f.numerator*pow(f.denominator,-1,P)%P
A=[[cv(x) for x in r] for r in d['A']]; n=len(A)
A=[r+[0]*(n-len(r)) for r in A]
b=[cv(x) for x in d['b']]
T=trees(p+1); Aphi={}; bad=[]; dens={}
def gam(k,t):
    if (k,t) in dens: return dens[(k,t)]
    g=k
    for ch in t: g*=gam(*ch)
    dens[(k,t)]=g; return g
cnt=0
for k in range(1,p+2):
    nb=0
    for t in T[k]:
        v=[1]*n
        for ch in t: v=[x*y%P for x,y in zip(v,Aphi[ch])]
        Aphi[(k,t)]=[sum(A[i][j]*v[j] for j in range(n))%P for i in range(n)]
        r=(sum(x*y for x,y in zip(b,v))-pow(gam(k,t),-1,P))%P
        if r: nb+=1
        cnt+=1
    print('order',k,'violated',nb,'of',len(T[k]))
print('row1',A[0][:3],'c1',sum(A[0])%P,'a_nn',A[-1][-1])
