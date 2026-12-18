"""aa61.py: the pair of class I ends found by planes.cpp modulo 61 (O30, Section 4; type A over I beta and over II alpha).
Recomputes both planes W = <J om, (t-x) om> as planes.cpp does, says whether v0 comes from F4 or F2, and evaluates the
twelve join numbers B(w', w), B(w', Jw), B(w', tw) (O30, Section 3): they must vanish.  Polynomials: lists, index j = coefficient of t^(j+1)."""
import sys
q=61; N=9
inv=lambda a: pow(a%q,q-2,q)
def J(f): return [0]+[f[j-1]*inv(j+1)%q for j in range(1,N)]
def X(f): return [0]+[f[j-1] for j in range(1,N)]
def lin(a,f,b,g): return [(a*x+b*y)%q for x,y in zip(f,g)]
def sh(f,x): return lin(1,X(f),-x,f)
def sc(f,ci): return [f[j]*pow(ci,j+1,q)%q for j in range(N)]
def nullsp(rows,nv):
    M=[list(r) for r in rows]; piv=[]; r=0
    for c in range(nv):
        p=next((i for i in range(r,len(M)) if M[i][c]%q),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=inv(M[r][c]); M[r]=[x*iv%q for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]%q: f=M[i][c]; M[i]=[(x-f*y)%q for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    out=[]
    for f in [c for c in range(nv) if c not in piv]:
        v=[0]*nv; v[f]=1
        for i,c in enumerate(piv): v[c]=(-M[i][f])%q
        out.append(v)
    return out
def rel(L,d): return nullsp([[L[j][i] for j in range(len(L))] for i in range(d)],len(L))
fct=[1]*20
for i in range(1,20): fct[i]=fct[i-1]*i%q
def B(f,g): return sum(f[i]*g[j]*fct[i+1]*fct[j+1]*inv(fct[i+j+3]) for i in range(N) for j in range(N))%q   # B(t^a,t^b) = a! b!/(a+b+1)!
def moments(st,a,b):
    pw=lambda x,e: pow(x,e,q)
    if st=='Ib':
        F=[(1+b)%q,2,3,4,5,6]; n=[0]
        for j in range(5): n.append((a*n[-1]+F[j])%q)
        e=[pw(a,j+1) for j in range(6)]; g=[0]*N; g[1]=1; g[2]=q-2; g[3]=1; g=J(J(g))
        ap=lambda F_,f: sum(x*y for x,y in zip(F_,f))%q
        p=ap(e,g); r=(-ap(n,g))%q; return [(r*e[j]+p*n[j])%q for j in range(6)]
    if st=='IIa':
        l=lambda x: (6*pw(x,4)-15*pw(x,3)+10*pw(x,2))%q; p=l(1); r=(-l(a))%q
        return [b%q]+[j*((p*pw(a,j-2)+r)%q)%q for j in range(2,7)]
def ends(st,a,b,c,x):
    m=moments(st,a,b); E=[[m[j] for j in range(5)],[m[j+1] for j in range(5)],[m[j+1]*inv(j+2)%q for j in range(5)]]
    V=nullsp(E,5); assert len(V)==2
    v1,v2=[V[0]+[0]*4,V[1]+[0]*4]
    L=rel([X(v1),X(v2),J(v1),J(v2),v1,v2],6); assert len(L)==1; L=L[0]
    out=[]
    if (L[0]*L[5]-L[1]*L[4])%q==0: out.append(('F4',lin(L[0],v1,L[1],v2) if (L[0] or L[1]) else lin(L[4],v1,L[5],v2)))
    if (L[2] or L[3]) and (L[0]*L[3]-L[1]*L[2])%q: out.append(('F2',lin(L[2],v1,L[3],v2)))
    res=[]
    for nm,o in out:
        v=sc(o,inv(c)); om=J(v); u=J(om); res.append((nm,o,[u,sh(om,x)]))
    return res
if __name__=='__main__':
    L=ends('Ib',47,39,58,35); R=ends('IIa',46,12,6,27)
    for nl,ol,W in L:
        for nr,orr,Wp in R:
            nums=[B(wp,h) for wp in Wp for w in W for h in (w,J(w),X(w))]
            print('left Ib %s, right IIa %s: the twelve join numbers'%(nl,nr),nums)
    for nl,ol,W in L: print('left v0 (%s):'%nl,ol[:6])
    for nr,orr,Wp in R: print('right v0 (%s):'%nr,orr[:6])
