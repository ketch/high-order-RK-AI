"""Projective node test for the finite dependent A2 pairs. All coordinates
of a fixed pair specialize at a degree-one place of its number field."""
import itertools as it
import math
import numpy as np
import sympy as S
from double_node import shape,conditions,bilinear,J as poly_J,run
from mixed_beta import lib,zeros
from drop import red
from double_controls import null

def evaluate(v,x,p):return sum(red(a,p)*pow(x,e[0],p) for e,a in v.items())%p

def make(f,other,w,op,lev,kind,p,zero_edge=False):
    # f is the tested end, other the opposite quintic; w its local center.
    names=['c']+(['y'] if op=='II' else [])+(['x'] if lev=='b' else [])
    R,*vs=S.polys.rings.ring(','.join(names),S.GF(p))
    pars=dict(zip(names,vs)); c=pars['c']; o=R.one; z=R.zero
    def pad(v):return (v+[z]*7)[:7]
    def mul(v,x):return [b-x*a for a,b in it.zip_longest(v,[z]+v,fillvalue=z)]
    def J(v):return [z]+[a*pow(j+2,-1,p) for j,a in enumerate(v)]
    def T(v):return [z]+v
    def det(A):
        if len(A)==1:return A[0][0]
        return sum(((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]) if a),z)
    # Rows span f,tf,Jf in V6. Compute linear quotient projection.
    fv=[int(a) for a in f[1:]]
    aa=[fv+[0],[0]+fv,[0]+[a*pow(i+2,-1,p)%p for i,a in enumerate(fv)]]
    piv=[]; i=0
    for j in range(6):
        k=next((k for k in range(i,3) if aa[k][j]%p),None)
        if k is None:continue
        aa[i],aa[k]=aa[k],aa[i]
        aa[i]=[a*pow(aa[i][j],-1,p)%p for a in aa[i]]
        for k in range(3):
            if k!=i:aa[k]=[(a-aa[k][j]*b)%p for a,b in zip(aa[k],aa[i])]
        piv.append(j);i+=1
    assert len(piv)==3
    def proj(v):
        a=pad(v)[:6]
        return [a[k]-sum((a[j]*r[k] for r,j in zip(aa,piv)),z) for k in range(6) if k not in piv]
    q=mul(mul([o],c),c) if op=='I' else mul(mul(mul([o],c),c*pow(2,-1,p)),pars['y'])
    if op=='I':q=T(q)
    h=J(q) if lev=='a' else mul(q,pars['x'])
    H=[proj(h),proj(T(h)),proj(J(h))]
    if lev=='b':H.append(proj(J(J(q))))
    dh=tuple(2 if i=='c' else 1 for i in names)
    dq=tuple(0 if i=='x' else j for i,j in zip(names,dh))
    wh=[dh,dh,dh]+([dq] if lev=='b' else [])
    gs=[(det([H[i] for i in combo]),tuple(map(sum,zip(*(wh[i] for i in combo))))) for combo in it.combinations(range(len(H)),3)]
    if kind=='F4':gs.extend((q,dh) for q in H[2])
    else:
        gs += [(H[0][i]*H[1][j]-H[0][j]*H[1][i],tuple(2*a for a in dh)) for i,j in it.combinations(range(3),2)]
        # J^2 h vanishes through 11, opposite (t-(1-w))other through 13.
        othercol=[0]*(len(other)+1)
        for i,a in enumerate(other):
            if zero_edge:
                othercol[i+1]=a*pow(i+1,-1,p)%p
            else:
                othercol[i]-=(1-w)*a;othercol[i+1]+=a
        moments=[sum(a*math.factorial(i)*math.factorial(j)*pow(math.factorial(i+j+1),-1,p)
                     for i,a in enumerate(othercol) if a)%p for j in range(1,8)]
        gs.append((sum((a*b for a,b in zip(J(J(h)),moments)),z),dh))
    if op=='II':
        y=pars['y']
        evalf=lambda x:sum((a*x**i for i,a in enumerate(f) if a),z)
        g=c**5*evalf(y)-y**3*(6*y*y-15*y*c+10*c*c)*evalf(c)
        if g:
            # These divisors are nonzero at all admissible physical openings.
            g=g.exquo(c*y*(y-c))
            gs.append((g,tuple(5 if j=='c' else 3 if j=='y' else 0 for j in names)))
    return [(g,d) for g,d in gs if g],len(names)

def residues(gs,point,p):
    ans=[]
    for g,d in gs:
        ans.append(sum(int(b)*math.prod(pow(x,a,p) for a,x in zip(e,point) if x is not None)
                       for e,b in g.items() if all(x is not None or i==j for x,i,j in zip(point,e,d)))%p)
    return ans

def mac(gs,dims,p):
    base=list(it.product(*(range(d+1) for d in dims))); col={e:i for i,e in enumerate(base)}
    data=[]
    for g,ds in gs:
        assert all(a<=b for a,b in zip(g.degrees(),ds))
        if any(a>b for a,b in zip(ds,dims)):continue
        shifts=list(it.product(*(range(b-a+1) for a,b in zip(ds,dims))))
        data.append((g,shifts))
    nr=sum(len(sh) for g,sh in data);nc=len(base)
    if nr<nc:return False
    assert nr*nc<20000000
    M=zeros(nr,nc);i=0
    for g,shifts in data:
        co=np.array([int(a)%p for a in g.values()],dtype=np.uint64)
        for u in shifts:
            M[i,[col[tuple(map(int.__add__,e,u))] for e in g]]=co;i+=1
    return lib.rowrank(M,nr,nc,p)==nc

def diagnostics(f,g,w,p,controls=False,zero_edge=False):
    bad=[]
    for op,lev,kind in it.product(('I','II'),('a','b'),('F2','F4')):
        gs,n=make(f,g,w,op,lev,kind,p,zero_edge=zero_edge)
        ds=tuple(max([ds[i] for q,ds in gs]+[0]) for i in range(n))
        ok=False
        for d in range(1,6):
            dims=tuple(a+d for a in ds)
            if math.prod(a+1 for a in dims)>1300:break
            if mac(gs,dims,p):
                ok=True;break
        if not ok:
            bad.append((op+lev,kind));continue
        if not controls:continue
        # Keep only branches used in the final certificate. Try points at
        # infinity too, since the certificate covers the projective closure.
        selected=None
        seen=set()
        for point in it.product((None,0,1,w,1-w,2),repeat=n):
            vals=residues(gs,point,p)
            nz=tuple(i for i,v in enumerate(vals) if v)
            assert nz
            if nz in seen:continue
            seen.add(nz)
            for j in nz:
                keep=[i for i in range(len(gs)) if i not in nz or i==j]
                if len(nz)==1 or mac([gs[i] for i in keep],dims,p):
                    selected=(keep,j,point);break
            if selected:break
        assert selected is not None
        keep,omitted,point=selected
        vals=residues(gs,point,p)
        assert vals[omitted] and all(vals[j]==0 for j in keep if j!=omitted)
        print("   ",op+lev,kind,"multidegree",dims,"rank",math.prod(a+1 for a in dims),
              "deletion control",selected,flush=True)
    return bad

def main():
    for iszero in (False,True):
        for m,n in it.combinations(range(1,6),2):
            bound=run(m,n,iszero)
            if not bound or bound.degree()<1:continue
            f,w=shape(m,n,iszero); A=conditions(f,w)
            for h,_ in bound.factor_list()[1]:
                if not iszero and h.degree()==1 and h(1)==0:continue
                for p in S.primerange(1009,1600):
                    a=next((a for a in range(1,p) if evaluate(h,a,p)==0 and evaluate(h.diff(h.ring.gens[0]),a,p)),None)
                    if a is not None:break
                else:raise ValueError("no place")
                M=[[evaluate(v,a,p) for v in r] for r in A]
                extra=[evaluate(v,a,p) for v in bilinear(poly_J(f))]
                gg=null(M,p)
                assert gg is not None and null(M+[extra],p) is None
                f0=[evaluate(v,a,p) for v in f];g0=[0]+gg;ww=0 if iszero else a
                left=diagnostics(f0,g0,ww,p)
                right=diagnostics(g0,f0,(1-ww)%p,p) if left else []
                assert not left or not right
                side='right' if left else 'left'
                print('[X] finite prefix exclusion',iszero,m,n,'factor degree',h.degree(),'simple root mod',p,a,
                      'using',side,'end',flush=True)
                args=(g0,f0,(1-ww)%p) if left else (f0,g0,ww)
                assert not diagnostics(*args,p,controls=True)
if __name__=='__main__':main()
