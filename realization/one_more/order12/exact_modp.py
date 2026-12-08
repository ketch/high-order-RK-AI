"""Exact test of the construction over a prime field: find zeros (c,g,x) of the reduced system in F_p^3 by enumeration, build the
19-stage tableau with build_exact.build, and check all 4095 caterpillar conditions exactly mod p (own loop, integers only).
Run: python3 exact_modp.py p [p ...]"""
import sys, random, time, numpy as np
import build_exact as B, reduced_exact as R
def field(p):
    class Fp:
        __slots__=("v",)
        def __init__(s,v): s.v=v%p
        def __add__(s,o): return Fp(s.v+(o.v if isinstance(o,Fp) else o))
        __radd__=__add__
        def __sub__(s,o): return Fp(s.v-(o.v if isinstance(o,Fp) else o))
        def __rsub__(s,o): return Fp(o-s.v)
        def __mul__(s,o): return Fp(s.v*(o.v if isinstance(o,Fp) else o))
        __rmul__=__mul__
        def inv(s):
            if s.v==0: raise ZeroDivisionError
            return Fp(pow(s.v,-1,p))
        def __truediv__(s,o): return s*(o if isinstance(o,Fp) else Fp(o)).inv()
        def __rtruediv__(s,o): return Fp(o)*s.inv()
        def __neg__(s): return Fp(-s.v)
        def __pow__(s,k): return Fp(pow(s.v,k,p))
        def __eq__(s,o): return s.v==(o.v if isinstance(o,Fp) else o%p)
    Fp.p=p; return Fp
def check(A,b,p):
    n=len(b); c=[sum(r)%p for r in A]; inv=[0]+[pow(k,-1,p) for k in range(1,14)]; bad=[0]*13; cnt=0
    st=[([1]*n,{0:1},0)]
    while st:
        x,P,L=st.pop(); cnt+=1
        if (sum(u*v for u,v in zip(b,x))-sum(q*inv[k+1] for k,q in P.items()))%p: bad[L]+=1
        if L<12:
            st.append(([sum(A[i][j]*x[j] for j in range(i))%p for i in range(n)],{k+1:q*inv[k+1]%p for k,q in P.items()},L+1))
            st.append(([u*v%p for u,v in zip(c,x)],{k+1:q for k,q in P.items()},L+1))
    return bad,cnt,c
for p in map(int,sys.argv[1:]):
    F=field(p); one=F(1); t0=time.time(); rnd=random.Random(1); K=B.Field(one,lambda q:(q.v if isinstance(q,F) else q%p)==0)
    Gi=K.inv(B.arr(R.weights_gram(one))); Gi=[[q.v for q in r] for r in Gi]; e=R.tL[1:]; i42=pow(R.tL[1],-1,p); zeros=[]
    for g in range(1,p):
        for x in range(1,p):
            if x==g: continue
            try: f=R.mirrored(F(g),F(x),one)[2]
            except ZeroDivisionError: continue
            f=[q.v for q in f[:5]]; P=[sum(Gi[i][j]*f[j] for j in range(5))%p for i in range(5)]
            if P[0]==0: continue
            ip=pow(P[0],-1,p)
            for c in range(1,p):
                if (2*P[1]+c*(6*P[2]+c*(12*P[3]+c*20*P[4])))%p: continue
                ka=-(P[0]+c*(2*P[1]+c*(3*P[2]+c*(4*P[3]+c*5*P[4]))))*ip%p
                v=-(sum(k*(k-1)*e[k-1]*pow(c,k-2,p) for k in range(2,7))+ka*2*e[1])*i42%p
                if (ka*2*P[1]+v*P[0])%p: continue
                try: s=R.system(F(c),F(g),F(x),one)
                except (ZeroDivisionError,StopIteration): continue
                if all(q.v==0 for q in s): zeros.append((c,g,x))
    print("p",p,"zeros of the reduced system",zeros,"%.0fs"%(time.time()-t0),flush=True)
    for z in zeros:
        errs={}; done=False
        for _ in range(400):
            q=[F(rnd.randrange(2,p)) for _ in range(9)]
            try: A,b,nod=B.build(K,*[F(t) for t in z],q[0],q[1:5],q[5:])
            except (AssertionError,ZeroDivisionError,StopIteration) as ex: errs[str(ex)[:40]]=errs.get(str(ex)[:40],0)+1; continue
            bad,cnt,c=check([[t.v for t in r] for r in A],[t.v for t in b],p)
            print("  zero",z,"tableau built; nodes",c,"words",cnt,"violated conditions by length",bad); done=True; break
        if not done: print("  zero",z,"no tableau; reasons",sorted(errs.items(),key=lambda t:-t[1])[:4])
