"""Reconstruct the certified predictor using the existing nonlinear stage construction."""
from common import *
work=Path(sys.argv[1]); name=sys.argv[2]; is20=name=='k17T1'
q,K,n0,precision=(20,17,47,290) if is20 else (18,16,39,179)
if name=='k15_recovered':K=15
setprec(1440)
D=json.loads((work/(name+'-moments.json')).read_text())
A=[[R(0)]*i for i in range(n0)]; b=[R(0)]*n0
for line in (work/f'seed{q}.txt').read_text().splitlines():
    t=line.split()
    if not t or t[0].startswith('#'):continue
    i=int(t[1])-1; z=blow(R(t[-1]),R('1e-'+str(precision))+R(t[-1]).rad())
    if t[0]=='a':A[i][int(t[2])-1]=z
    else:b[i]=z
dead=(set(range(22))-{0,13,19,20,21}) if is20 else set(range(1,14))
for i in dead:
    assert b[i].has0()
    b[i]=R(0)
A.append(b); c=[sum(r,R(0)) for r in A]
assert (c[-1]-1).has0()
c[-1]=R(1)
def unit(k,n):return [R(int(i==k)) for i in range(n)]
rows=[(99,pows(R(0),q),unit(0,n0+1)),(q,pows(R(1),q),unit(n0,n0+1))]
for k in range(q):
    rows.append((q-1-k,[R(Fraction(1,j+k+1)) for j in range(q-k)],
                 [w*x**k for w,x in zip(b,c)]+[R(0)]))
def combo(j,t):
    avail=[(f[:j+1],r) for o,f,r in rows if o>=j]
    M=list(zip(*(f for f,r in avail))); ids=pick(M,len(avail))
    a=solve1([M[i] for i in ids],[t[i] for i in ids])
    assert all((dot(row,a)-u).has0() for row,u in zip(M,t))
    return [dot(a,[r[i] if i<len(r) else R(0) for _,r in avail]) for i in range(len(A))]
def stage(o,x,f,evaluation):
    g=combo(o-1,nJ(f))
    if evaluation:m=[R(0)]*len(A);z=R(1)
    else:
        prev=combo(o-1,ns(f,x))
        assert all(prev[i].is0() for i in dead)
        m=[v/(x-y) for v,y in zip(prev,c)]
        z=f[0]+sum(m,R(0));chk(z)
    row=[(g[i]+dot(m[i+1:],[r[i] for r in A[i+1:]]))/z for i in range(len(A))]
    assert (sum(row,R(0))-x).has0()
    A.append(row); c.append(x); rows.append((o,f,[-v for v in m]+[z]))
for o,x,f in D['stages']:stage(o,dec(x),list(map(dec,f)),False)
marks=list(map(dec,D['marks4']+[D['last']]))
idx=[0,n0]
for x in marks:
    idx.append(len(A));stage(K+1,x,pows(x,K+1),True)
B=[combo(K,unit(i,K+1)) for i in range(K+1)]
assert len(A)==(61 if name=='k15_recovered' else 76 if is20 else 68)
(work/(name+'-predictor.json')).write_text(json.dumps(dict(K=K,A=[list(map(enc,r)) for r in A],
                B=[list(map(enc,r)) for r in B],mark_stages=idx,ratios=list(map(enc,marks)))))
print('Certified predictor:',len(A),'stages, dense order',K+1,'maximum tableau radius',small(biggest([v.rad() for r in A for v in r])))
