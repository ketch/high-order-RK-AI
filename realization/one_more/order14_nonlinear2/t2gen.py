"""Like t2modp.py, with the hidden nodes c_6', c_7' (type I) and c_8', c_9' (alpha) of the right half chosen at random.  t2gen.py q file samples
For every linear solution: tableau, tests, values of t_1, t_2 at stage 25, and the span of the six quantities."""
import sys, numpy as np
from rel6 import *
def kill(F,fs,n): return F.null(fs,n)
def hidden(F,nd,fn):
    """new (nodes, functionals) of stages 5..13 with the same flags (functionals of the stages 7, 9, 10..13 unchanged); scale 1"""
    p=F.p; iv=F.inv; nd=list(nd); fn=[list(f) for f in fn]; J=lambda f:[0]+[a*iv(j+2)%p for j,a in enumerate(f)]    # f: coefficients of t^1..; result too
    sh=lambda f,x:[(a-x*b)%p for a,b in zip([0]+f,f+[0])]; ap=lambda N,f:sum(a*b for a,b in zip(N,f))%p
    if nd[1]!=nd[2]:                                      # type I: N_7 = f'(1) + dd f'(0)
        N=fn[2]; a=(N[2]-N[1])%p; dd=(N[0]*iv(a)-1)%p
        while 1:
            c6=F.rnd.randrange(2,p); m=(iv(c6)-1)%p; t=-dd*iv(m)%p
            if t==p-1: continue
            c7=iv(t+1)
            if c7 not in (0,1,c6): break
        nd[1],nd[2]=c6,c7; fn[1]=[(1+m)%p,2,3,4,0,0,0]
    # U_4(7) = <q>; M_5(9) = <N_7, nu_8, N_9>
    q=F.null([fn[0][:4],fn[1][:4],fn[2][:4]],4); assert len(q)==1; q=q[0]
    if nd[3]!=nd[4]:
        M5=[fn[2][:5],fn[3][:5],fn[4][:5]]
        for _ in range(200):
            x=F.rnd.randrange(1,p); E=[[ap(m,J(q)) for m in M5],[ap(m,sh(q,x)) for m in M5]]; N=F.null(E,3)
            if len(N)!=2: continue
            v=next((n for n in N if n[1] or n[2]),None); nu=[sum(a*m[j] for a,m in zip(v,M5))%p for j in range(5)]
            if F.rank([M5[0],nu],5)<2: continue
            # N_9 (t-y) in <N_7, nu>
            N9=fn[4]; s,f=F.solve([[N9[j],M5[0][j],nu[j]] for j in range(5)],[N9[j+1] for j in range(5)],3)
            if s is None or s[0]==x: continue
            sJ,_=F.solve([[M5[0][j],nu[j]] for j in range(5)],[N9[j+1]*iv(j+2) for j in range(5)],2)
            if sJ is None: continue
            nd[3],nd[4]=x,s[0]; fn[3]=nu+[0,0]; break
    return nd,fn
def complete2(F,l,tries=60):
    S,od,nd,fn=parse(l); p=F.p; why={}
    HL0,x=left(F,S)
    if HL0 is None: return None,x
    for _ in range(tries):
        c2,c3=F.rnd.sample(range(2,p),2); n2,f2=hidden(F,nd,fn); HR,y=right(F,S['c'],od,n2,f2,c2,c3)
        if HR is None: why[y]=why.get(y,0)+1; continue
        U=weight(F,HR)
        if len(U)!=1: why['dim U']=1; continue
        om=refl(U[0],p); nu=[sum(a*F.inv(i+j+1) for i,a in enumerate(om))%p for j in range(8)]
        HL=tuple([list(r) for r in q] if k==0 else list(q) for k,q in enumerate(HL0)); e=left2(F,HL,S,x[0],x[1],nu)
        if e: return None,e
        T=join(F,HL,HR)
        if isinstance(T,str): why[T]=why.get(T,0)+1; continue
        if 0 in T[2]: why['eta=0']=why.get('eta=0',0)+1; continue
        return T,(S,n2)
    return None,why
if __name__=='__main__':
    q,ns=int(sys.argv[1]),int(sys.argv[3]); F=Fp(q,3); seen=set(); word='SOL' if len(sys.argv)>4 else 'SOL clean'
    for l in open(sys.argv[2]):
        if not l.startswith(word): continue
        S,od,nd,fn=parse(l); key=(S['c'],tuple(sorted((S['w0'],S['wp'],S['w1'],S['w2'],S['w3']))),S['d'],S['k'],tuple(nd[:1]+sorted(nd[-3:])))
        if key in seen: continue
        seen.add(key); V=[]; first=None; why=None
        for _ in range(3*ns):
            T,i=complete2(F,l)
            if T is None: why=i; break
            Ab=ordinary(F,T)
            if first is None: first=(T[1],sum(caterpillars(F,T,13)))
            try: t,v=vals(*Ab,q)
            except AssertionError as e: why=str(e); continue
            V.append(v+[int(t[0][24]),int(t[1][24]),1])
            if len(V)==ns: break
        print('q',q,S,'|',nd,flush=True)
        if not V: print('    no data:',why); continue
        M=np.array(V); r=lambda I:len(rr(M[:,I].copy(),q)[1]); R,pv=rr(M[:,6:].copy(),q); print('    violated words',first[1],'nodes',first[0],'\n    samples',len(V),'rank of six values',r([0,1,2,3,4,5]),'and 1:',r([0,1,2,3,4,5,8]),' affine relations between t_1(25), t_2(25), 1:',kernel(R,pv,3,q).tolist(),flush=True)
