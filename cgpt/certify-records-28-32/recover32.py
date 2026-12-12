"""Recover numerical moment coordinates from a published tableau for use as a Newton start."""
from pathlib import Path
import sys, re
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/exact33-34'))
from common import *
from opening import root_k
work=Path(sys.argv[1]); number=int(sys.argv[2]); part=sys.argv[3]
tag=f'Z32s_{number}'
ref=root/f'realization/diag32/methods/erk32_115_{tag}d.txt'
setprec(2400)
n=115; first=61
table=[[R(0)]*i for i in range(n)]; b=[R(0)]*n
for line in ref.read_text().splitlines():
    t=line.split()
    if t[0]=='a':table[int(t[1])-1][int(t[2])-1]=R(t[3])
    if t[0]=='b':b[int(t[1])-1]=R(t[2])
nodes=[sum(r,R(0)) for r in table]
a=nodes[39]; marks=[v/a for v in nodes[55:61]]
def unit(i,n):return [R(int(i==j)) for j in range(n)]
def value(t):return mid(t).str(150,False)
def combo_matrix(fs,rhs):
    M=list(zip(*fs)); ids=pick(M,len(fs))
    coeff=solve([M[i] for i in ids],[rhs[i] for i in ids])
    used=set(ids)
    res=[[dot(row,col)-target for col,target in zip(zip(*coeff),ts)] for i,(row,ts) in enumerate(zip(M,rhs)) if i not in used]
    return list(zip(*coeff)),res

if part=='first':
    q=18;K=15
    A=[[t/a for t in r] for r in table[:first]]
    c=[t/a for t in nodes[:first]]; z=[R(1)]*first
    rows=[(99,pows(R(0),q),unit(0,40)),(q,pows(R(1),q),unit(39,40))]
    for j in range(q):
        rows.append((q-1-j,[R(Fraction(1,i+j+1)) for i in range(q-j)],
                    [x*ci**j for x,ci in zip(A[39],c)]+[R(0)]))
    orders=[11]+[12]*2+[13]*3+[14]*4+[15]*5
    start=40
else:
    O=json.loads((work/f'erk32_115_{tag}-open.json').read_text())
    kk=root_k()
    def poly(seq):return ev([R(Fraction(t)) for t in seq],kk) if seq else R(0)
    rt=poly(O['disc'][0]).sqrt()
    def cv(t):return poly(t[0])+rt*poly(t[1])
    oc=list(map(cv,O['c'])); oz=list(map(cv,O['z']))
    d=(1-nodes[-2])/oc[1]
    c=[(1-t)/d for t in nodes[first:][::-1]]
    z=oz+[R(1)]*(len(c)-15)
    scales=[x/y for x,y in zip(b[first:][::-1],z)]
    A=[[table[n-1-j][n-1-i]*scales[j]/(d*scales[i]) for j in range(i)] for i in range(len(c))]
    orig=[(o,list(map(cv,f)),list(map(cv,r))) for o,f,r in O['rows']]
    base={7:[orig[0]]+orig[-6:-1],8:[orig[0]]+orig[-4:-1],9:[orig[0],orig[-1]]}
    rows=[]
    log=root/f'realization/diag32/logs/{tag}.buildd.log'
    orders=[int(i) for i in re.findall(r'^   order (\d+) node',log.read_text(),re.M)][:30]
    assert len(orders)==30
    start=15
stages=[]
for i,o in enumerate(orders,start):
    old=[(f,r) for j,f,r in rows if j>=o-1]
    if part!='first':old=[(f,r) for _,f,r in base.get(o-1,[orig[0]])]+old
    fs=[(f+[R(0)]*o)[:o] for f,r in old]
    units=[unit(j,o+1) for j in range(o+1)]
    co,fit=combo_matrix(fs,list(zip(*([nJ(f) for f in units]+[ns(f,c[i]) for f in units]))))
    def row(coeff):return [dot(coeff,[r[j] if j<len(r) else R(0) for _,r in old]) for j in range(i)]
    L=[row(w) for w in co]
    images=[]; mx=[]
    for j in range(o+1):
        g=L[j];m=[v/(c[i]-y) for v,y in zip(L[j+o+1],c)]
        mx.append(m)
        out=[g[k]+dot(m[k+1:],[r[k] for r in A[k+1:i]]) for k in range(i)]
        images.append(out+[units[j][0]+dot(m,z[:i])])
    M=list(map(list,zip(*images))); rhs=A[i]+[z[i]]
    for rr in fit:
        M.extend([rr[:o+1],rr[o+1:]]);rhs.extend([R(0),R(0)])
    # Determine the identifiable coordinates from the tableau itself. A
    # functional gauge valid on polynomials need not preserve its seed row.
    scale=[max(max(abs(real(x)) for x in rr),abs(real(v)),1e-55) for rr,v in zip(M,rhs)]
    if part=='second':
        # The chosen base rows in the linear correction have literal
        # predecessors. Here their pivot moments give a usable gauge.
        older=[(f+[R(0)]*(o+1))[:o+1] for j,f,r in rows if j>=o]
        older.extend([(f+[R(0)]*(o+1))[:o+1] for _,f,r in base.get(o,[orig[0]])])
        piv=pick(list(zip(*older)),len(older))
        free=[j for j in range(o+1) if j not in piv]
        slim=[[r[j] for j in free] for r in M]
        scale=[max(max(abs(real(x)) for x in rr),abs(real(v)),1e-60) for rr,v in zip(slim,rhs)]
        ids=pick([[x/R(str(s)) for x in rr] for s,rr in zip(scale,slim)],len(free))
    else:
        norm=[[mid(x/R(str(s))) for x in rr] for s,rr in zip(scale,M)]
        tmp=[r[:] for r in norm]; I=list(range(len(M))); Jcol=list(range(o+1))
        ids=[];free=[]
        while I and Jcol:
            ix,jx=max(((k,h) for k in I for h in Jcol),key=lambda ij:abs(real(tmp[ij[0]][ij[1]])))
            pivot=tmp[ix][jx]
            if abs(real(pivot))<1e-40:break
            I.remove(ix);Jcol.remove(jx);ids.append(ix);free.append(jx)
            for k in I:
                w=tmp[k][jx]/pivot
                for h in Jcol:tmp[k][h]=mid(tmp[k][h]-w*tmp[ix][h])
    slim=[[r[j] for j in free] for r in M]
    u=solve1([slim[k] for k in ids],[rhs[k] for k in ids])
    f=unit(0,o+1);f=[R(0)]*len(f)
    for j,x in zip(free,u):f[j]=mid(x)
    err=biggest([(dot(r,f)-v)/R(str(s)) for r,v,s in zip(M,rhs,scale)])
    print(i,o,'scaled fit error',small(err),'absolute',small(biggest([dot(r,f)-v for r,v in zip(M,rhs)])),flush=True)
    m=[dot(f,col) for col in zip(*mx)]
    rows.append((o,f,[-v for v in m]+[R(1)]))
    stages.append([o,value(c[i]),list(map(value,f))])
if part=='first':out=dict(K=15,q=18,w=6,marks=list(map(value,marks)),stages=stages);name='k15_recovered'
else:
    out=dict(K=15,e=14,I=9,op=5,marks=list(map(value,[a]+[a*x for x in marks])),x=list(map(value,c[-9:])),d=value(d),stages=stages);name=tag
(work/(name+'.json')).write_text(json.dumps(out))
