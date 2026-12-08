"""Case (B2) again, without floating-point numbers: intervals with integer endpoints in units of 2^-80, every operation rounded outward (floor/ceiling).
Written separately from b2.cpp; statement (a), (b), (c) as described there. Differences: only the conditions K = x3, x4 and K = none in (c) are used first, weights
are bounded by w_i = J_i/Pi_i only, and boxes are bisected in the widest of the four nodes. Run: python3 b2_integer.py [first case, last case]"""
import itertools, sys, time
P=80; ONE=1<<P; BIG=1<<400
def R(a,b): return ((a<<P)//b,-((-a<<P)//b))
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def sub(a,b): return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]); return (min(p)>>P,-((-max(p))>>P))
def inv(a):
    """a >= 0"""
    assert a[0]>=0 and a[1]>0; return ((1<<2*P)//a[1], BIG if a[0]==0 else -((-1<<2*P)//a[0]))
def neg(a): return (-a[1],-a[0])
def sq(a): m=mul(a,a); return (max(m[0],0),m[1])
def meet(a,b): return (max(a[0],b[0]),min(a[1],b[1]))
pt=lambda v:(v,v)
F=[None]+[R(1,k) for k in range(1,9)]; T23,T13,S6,HALF=R(2,3),R(1,3),R(1,6),pt(ONE//2)
def cub(a,b,c,k):
    a,b,c=pt(a),pt(b),pt(c); ab=mul(a,b); s=add(add(a,b),c); d=add(ab,mul(c,add(a,b)))
    return sub(add(sub(F[k+4],mul(s,F[k+3])),mul(d,F[k+2])),mul(mul(ab,c),F[k+1]))
OTH=[[k for k in range(4) if k!=i] for i in range(4)]; COR=list(itertools.product((0,1),repeat=3))
def test(x,av):
    """None if the box has no solution, else the contracted box"""
    x=list(x)
    for rep in range(2):
        for i in (1,2,3): x[i]=(max(x[i][0],x[i-1][0]),x[i][1])
        for i in (2,1,0): x[i]=(x[i][0],min(x[i][1],x[i+1][1]))
        if any(a>b for a,b in x): return None
        aJ=[]                                                              # |J_i| = (-1)^i J_i, i = 1..4
        for i in range(4):
            s=1 if i%2 else -1; lo,hi=BIG,-BIG; zl,zh=BIG,-BIG; good=True
            for co in COR:
                a=[x[k][c] for k,c in zip(OTH[i],co)]; v=cub(*a,1); v=v if s>0 else neg(v); lo=min(lo,v[0]); hi=max(hi,v[1])
                if v[0]<=0: good=False
                elif good: n=cub(*a,2); n=n if s>0 else neg(n); z=mul(n,inv(v)); zl=min(zl,z[0]); zh=max(zh,z[1])
            if hi<=0: return None
            if good:
                x[i]=meet(x[i],(zl,zh))
                if x[i][0]>x[i][1]: return None
            aJ.append((max(lo,0),hi))
    m=max(sub(cub(x[0][a],x[1][b],x[2][c],1),mul(pt(x[3][d]),cub(x[0][a],x[1][b],x[2][c],0)))[1] for a,b,c in COR for d in (0,1))
    if m<0: return None
    # L = -Lam > 0; L = x_i |J_i| D_i with D_i = -(-1)^i (E_i-2x_i/3) >= 0
    L=(0,BIG); xJ=[mul(x[i],aJ[i]) for i in range(4)]; D=[]
    for i in range(4):
        a,b=av[i][0],av[i][-1]; lo=mul(x[i],T13) if a==i else sub(x[a],mul(T23,x[i])); hi=mul(x[i],T13) if b==i else sub(x[b],mul(T23,x[i])); d=(max(lo[0],-mul(x[i],S6)[1]),hi[1])
        if i%2: d=neg(d)
        d=(max(d[0],0),d[1])
        if d[0]>d[1]: return None
        D.append(d); L=meet(L,mul(xJ[i],d))
        if L[0]>L[1]: return None
    for rep in range(2):
        for i in range(4):
            if xJ[i][1]<=0: return None
            D[i]=meet(D[i],mul(L,inv(xJ[i])))
            if D[i][0]>D[i][1]: return None
            L=meet(L,mul(xJ[i],D[i]))
            if L[0]>L[1]: return None
    T=[]
    for i in range(4):
        E=add(mul(T23,x[i]),neg(D[i]) if i%2 else D[i]); n=[x[k] for k in av[i]]
        if len(n)==1: Q=sq(n[0])
        else:
            e2=sq(E); ql,qh=e2[0],ONE
            for a,b in zip(n[:-1],n[1:]): ql=max(ql,sub(mul(add(a,b),E),mul(a,b))[0],sub(e2,mul(sub(E,a),sub(E,b)))[0])
            a,b=n[0],n[-1]; qh=min(qh,sub(mul(add(a,b),E),mul(a,b))[1],sub(e2,mul(sub(E,a),sub(E,b)))[1]); Q=(ql,qh)
            if ql>qh: return None
        pi=pt(ONE)
        for k in OTH[i]: d=sub(x[i],x[k]) if k<i else sub(x[k],x[i]); pi=mul(pi,(max(d[0],0),d[1]))
        if pi[1]<=0: return None
        w=meet(mul(aJ[i],inv((max(pi[0],0),pi[1]))),(0,ONE//2))
        if w[0]>w[1]: return None
        T.append(mul(mul(w,x[i]),sub(Q,mul(sq(x[i]),HALF))))               # 2 b_i v_i
    for K in (3,2,None,1,0):
        s=(0,0)
        for i in range(4):
            if K is None: s=add(s,T[i])
            elif i!=K: d=sub(x[K],x[i]); d=(max(d[0],0),d[1]) if i<K else (d[0],min(d[1],0)); s=add(s,mul(T[i],d))
        if s[0]>0 or s[1]<0: return None
    return x
CASES=[(pr,e) for pr in itertools.permutations(range(4)) for e in range(4) if e==pr[3] or pr[3]==3]; assert len(CASES)==42
if __name__=='__main__':
    i0,i1=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,41); tot=0; t0=time.time()
    for ci in range(i0,i1+1):
        pr,e=CASES[ci]; av=[None]*4; a={e}
        for i in pr: av[i]=sorted(a); a=a|{i}
        st=[[(0,ONE)]*3+[(0,ONE) if e==pr[3] else (ONE,ONE)]]; n=0
        while st:
            n+=1; assert n<200000,'not excluded'; x=test(st.pop(),av)
            if x is None: continue
            k=max(range(4),key=lambda i:x[i][1]-x[i][0]); lo,hi=x[k]; assert hi-lo>ONE>>30,('point not excluded',x); m=(lo+hi)//2; y=list(x); y[k]=(lo,m); x[k]=(m,hi); st+=[x,y]
        tot+=n; print('case',ci,'order',''.join(str(i+1) for i in pr),'e = x%d'%(e+1),'excluded, boxes',n,flush=True)
    print('cases',i0,'to',i1,'all excluded; boxes',tot,'time %.0f s'%(time.time()-t0))
