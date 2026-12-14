"""Check both eigenlines over every residue field and export polynomial coordinates."""
import sys,json,os
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from round4_degrees import ar,rat,a,b,pol,build,normalize,inverse_pairing
from ia_curve import curves
from interpolation import factors
from itertools import combinations
p=1000003
def read(h):return ar.read(' '.join(map(str,h)))
def coefficients(v):return [int(ar.coef(v.p,j)) for j in range(ar.deg(v.p)+1)]
def ev(A,v):return ar.E(ar.evaluate(A.p,v.p))
def deg(v):return ar.deg(v.p)
def g0(m):return len(m)-1
from paired import *
def matrices(f,z):
 v=dop(f,z);left=[f,v];monos=[[0]*j+[1] for j in range(1,7)];M=[[pair(q,t) for t in monos] for q in [f,v,J(f),J(v)]]
 R,piv=rref(M);assert len(piv)==4
 free=sorted(set(range(6))-set(piv));N=[]
 for j in free:
  n=[ar.elt(0) for _ in range(7)];n[j+1]=ar.elt(1)
  for i,k in enumerate(piv):n[k+1]=-R[i][j]
  N.append(n)
 H=[[pair(der(n),q)-n[1]*q[1]*Fraction(1,56) for q in left] for n in N]
 V=[[pair([0]+der(n),q) for q in left] for n in N]
 L=matmul(V,matrix_inverse2(H));S=[]
 for i,n in enumerate(N):
  ln=plus(scale(N[0],L[i][0]),scale(N[1],L[i][1]))
  u=plus(plus(plus([0]+der(n),scale(der(ln),-1)),scale(der(K),ln[1])),n)
  s=[u[j+1] for j in free];S.append(s)
  assert not any(plus(u,plus(scale(N[0],-s[0]),scale(N[1],-s[1]))))
 return N,L,S
def IIb(m):
 # X as a polynomial variable, h_i=m_{i+1}-X m_i.
 plus=ar.add;prod=ar.times
 def mul(*v):
  t=[ar.elt(1)]
  for z in v:t=prod(t,z)
  return t
 def su(*terms):
  t=[]
  for s,h in terms:t=plus(t,ar.scale(h,s))
  return t
 h=[[m[i+1],-m[i]] for i in range(5)];u,v,w,y,z=h
 D=su((1,mul(u,w)),(-1,mul(v,v)));S=su((1,mul(u,y)),(-1,mul(v,w)));P=su((1,mul(v,y)),(-1,mul(w,w)))
 rec=su((1,mul(D,z)),(-1,mul(S,y)),(1,mul(P,w)))
 A=su((6,mul(D,z)),(-10,mul(P,w)));B=su((-15,mul(D,y)),(10,mul(S,w)))
 G=su((4*m[5],D),(-6*m[4],S),(10*m[3],P));E=su((-3*m[4],D),(5*m[3],S),(-10*m[2],P))
 eq=su((1,mul(A,E)),(-1,mul(B,G)));en=su((1,mul(D,G,G)),(1,mul(S,G,E)),(1,mul(P,E,E)))
 return rec,eq,ar.gcd(rec,eq)

def source(D,t,c,C,P,Q,N,I,sigma,be):
    assert not ev(C,t)
    for row in P,Q:assert not sum(ev(v,t)*c**i for i,v in enumerate(row))
    assert c and t and D and (t-D) and (t-1) and (D-1)
    nn=[ev(v,t)*c**j for j,v in enumerate(N)]
    f=[ar.elt(0)]+[sum(nn[j]*rat(I[i,j],p) for j in range(6)) for i in range(6)]
    z=1-c*t; y=1-c*D
    u=plus(dop(f,z),scale(f,sigma))
    assert not any(plus(plus(dop(u,y),u),scale(f,-be)))
    assert f[1] and u[1] and any(f[i]*u[j]-f[j]*u[i] for i,j in combinations(range(1,7),2))
    return f,u,z,y

def assignments(f,u,z0,y0,extra=False):
    n,L,S=matrices(f,z0)
    ss=S[0][0]+S[1][1];ls=matmul(L,S);B=ls[0][0]+ls[1][1]
    trL=L[0][0]+L[1][1];detL=L[0][0]*L[1][1]-L[1][0]*L[0][1]
    assert not (B*B-B*ss*trL+detL*ss*ss)
    z=B/ss;y=trL-z
    assert y-z and all(1-r-v for r in (y0,z0) for v in (z,y))
    lines=[]
    for w in (z,y):
        g=[L[1][0],w-L[0][0]]
        if not any(g):g=[w-L[1][1],L[0][1]]
        assert any(g) and all(not (sum(g[i]*L[i][j] for i in range(2))-w*g[j]) for j in range(2))
        v=plus(scale(n[0],g[0]),scale(n[1],g[1]))
        assert v[1]
        lines.append(scale(v,v[1].inv()))
    for w,Y,g,e in [(z,y,*lines),(y,z,*lines[::-1])]:
        v=dop(g,w)
        i,j=next((i,j) for i,j in combinations(range(1,7),2) if g[i]*e[j]-g[j]*e[i])
        s=(v[j]*e[i]-v[i]*e[j])/(g[i]*e[j]-g[j]*e[i])
        v=plus(v,scale(g,s))
        assert v[1] and all(not (r*e[1]-q*v[1]) for r,q in zip(v,e))
        for left in (f,u):
            for right in (g,v):
                assert not pair(left,right) and not pair([0]+left,right) and not pair(J(left),right)
        check=plus(dop(v,Y),v);beta=check[1]/g[1]
        scalar=not any(plus(check,scale(g,-beta)))
        assert scalar==(not (w-z))
        moments=[pair(J(g),[0]*j+[1]) for j in range(1,7)]
        recurrence,minor,gcd=IIb(moments)
        assert len(recurrence)==4 and len(gcd)==1
        if extra:
            a,b,c,d,e=moments[1:]
            mon=[c**3,b*c*d,b*b*e,a*d*d,a*c*e]
            for co in [(-20,44,-26,-27,29),(-675,1440,-800,-864,900)]:
                assert sum(v*r for v,r in zip(co,mon)), 'vanishing additional opening cubic'
        yield dict(w=w,Y=Y,s=s,beta=beta,g=g[1:],m=moments,rec=recurrence,minor=minor,scalar=scalar)

def run(w):
    coeff=[list(map(int,line.split())) for line in (w/'identity').open()]
    (base,)=([v%p for v in row[2:]] for row in (list(map(int,s.split())) for s in (w/'factors').open()) if row[1]==423)
    ar.init(p)
    P,Q,(C,)=curves()
    n,s,be,*_=build()
    N=[normalize(n[i])[0]*((a*a*b*b)/normalize(n[i])[1]) for i in range(1,7)]
    I=inverse_pairing()
    cnum,cden=[],[]
    with (w/'Ia').open() as fp:
        for k in range(3):
            terms=[list(map(int,fp.readline().split())) for _ in range(int(fp.readline()))]
            if k==0:
                row=[{} for i in range(19)]
                for i,j,v,d in terms:assert d==1;row[j][i]=v
                curve=[[q.get(i,0)%p for i in range(max(q)+1)] for q in row]
            else:
                val=sum((Fraction(v,d)*a**i*b**j for i,j,v,d in terms),pol(0))
                if k==1:cnum=val
                else:cden=val
    F=factors(base)
    assert sorted((len(h)-1,e) for h,e in F)==[(i,1) for i in [1,2,4,81,128,206]]
    data={}
    for h in [base]+[k for k,e in sorted(F,key=lambda v:len(v[0]))]:
        ar.set_ring(read(h));D=ar.reduced(read([0,1]))
        cr=lambda r:ar.reduced(read([v%p for v in r]))
        u16,u17=cr(coeff[17]),cr(coeff[18])
        t=u16/u17-cr(curve[17])/cr(curve[18])
        assert sum(j*cr(curve[j])*t**(j-1) for j in range(1,19))
        candidate_value=ar.elt(0)
        for row in reversed(coeff[1:]):candidate_value=candidate_value*t+cr(row)
        candidate_value.inv()
        c=ev(cnum,t)/ev(cden,t)
        val=lambda r:ev(r[0],t)/ev(r[1],t)
        sigma,beta=val(normalize(s)),val(normalize(be))
        oa=val(normalize(n[2]))/2-1;ob=val(normalize(n[1]))
        assert oa
        f,u,z,y=source(D,t,c,C,P,Q,N,I,sigma,beta)
        def serialize(d):
            return {k:([coefficients(x) for x in v] if isinstance(v,list) else coefficients(v) if isinstance(v,ar.E) else v) for k,v in d.items()}
        tests=[serialize(d) for d in assignments(f,u,z,y)]
        if h==base:
            data=dict(prime=p,basis="ascending powers of D",eliminant=h,source=serialize(dict(T=t,c=c,a=oa,b=ob,s=sigma,beta=beta,f=f[1:],u=u[1:],z=z,y=y)),opposite=tests)
            continue
        print('[M] orbit',len(h)-1,'source scalar rows, rank four, invertible H, plane membership, twelve joint moments pass; opposite scalar rows',*[d['scalar'] for d in tests],'; both II-beta cubic/minor gcd degrees 0')
        if len(h)==2:
            rec=[v[0] if v else 0 for v in tests[0]['rec']]
            minor=[v[0] if v else 0 for v in tests[0]['minor']]
            linear,=[v for v,e in factors(rec) if len(v)==2]
            X=-linear[0]%p
            value=lambda row:sum(v*pow(X,j,p) for j,v in enumerate(row))%p
            assert not value(rec) and value(minor)
            print('[M] delete AE-BG from the cubic/minor pair: D,T,c',*[(v or [0])[0] for v in map(coefficients,[D,t,c])], 'simple node',tests[0]['w'][0], 'X',X,'cubic',value(rec),'deleted minor',value(minor))

    out=Path(__file__).with_name('ia-roots-mod.json')
    rep=json.dumps(data,separators=(',',':'))+'\n'
    if '--emit' in sys.argv:out.write_text(rep)
    else:assert out.read_text()==rep
if __name__=='__main__':run(Path(sys.argv[1]))
