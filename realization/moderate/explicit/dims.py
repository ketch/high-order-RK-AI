"""Dimension count for the polynomial game (heuristic: generic ranks).  State u_j=dim U(j), j=1..J.
Move of order H: allowed if 2u_{H-1}<u_H (or = with eq flag: root of a determinant). python3 dims.py"""
import heapq,sys
J=14
def seed(q): # order q method plus evaluation at 1: A(j)=<E0,E1,mu t^i, i<=q-1-j>
    u=[0]*(J+1)
    for j in range(1,J+1):
        a=1+(1 if j<=q else 0)+max(0,q-j)
        u[j]=max(0,j+1-a)
    return tuple(u)
S={q:s for q,s in [(2,2),(3,3),(4,4),(5,6),(6,7),(7,9),(8,11),(9,13),(10,15),(11,17)]}
def run(eqmax,smax,maxK=11,seeds=S):
    start=[(1,0,tuple(range(0,J+1)),('E0',))]+[(s+1,0,seed(q),('q%d'%q,)) for q,s in seeds.items()]
    layers={}
    for s,e,u,h in start: layers.setdefault(s,{})[(u,e)]=h
    best={}
    for s in range(1,smax+1):
        L=layers.get(s,{})
        # dominance
        keys=sorted(L,key=lambda k:(sum(k[0]),k[1])); keep=[]
        for k in keys:
            if not any(e2<=k[1] and all(a<=b for a,b in zip(u2,k[0])) for u2,e2 in keep): keep.append(k)
        for (u,e) in keep:
            h=L[(u,e)]
            K=next(j for j in range(1,J+1) if u[j]>0)-1
            best.setdefault((K,s),{})
            b=best[(K,s)]
            if K+1<=J and (e not in b or u[K+1]<b[e][0]): b[e]=(u[K+1],h,u)
            for H in range(K+1,min(J,maxK+1)+1):
                d=u[H]-2*u[H-1]
                ne=e
                if H-1>0 and u[H-1]>0:
                    if d<0: continue
                    if d==0: ne=e+1
                if ne>eqmax: continue
                v=tuple(x-1 if 0<j<=H and x>0 else x for j,x in enumerate(u))
                layers.setdefault(s+1,{}).setdefault((v,ne),h+(H,))
    return best
if __name__=='__main__':
    eq=int(sys.argv[1]) if len(sys.argv)>1 else 0
    best=run(eq,34)
    tab={}
    for K in range(1,11):
        ss=sorted(s for (k,s) in best if k==K)[:2]
        for s in ss:
            print(K,s,{e:(x[0],' '.join(map(str,x[1]))) for e,x in best[(K,s)].items()})
            tab[(K,s)]=min(x[0] for x in best[(K,s)].values())
    for p in range(6,24):
        r=[]
        for (K,s),u in tab.items():
            e=p-3-K
            for (k2,s2),u2 in tab.items():
                if k2==e and e<=K and p<=2*K+4 and u+u2<=e+2: r.append((s+s2,(K,s,u),(e,s2,u2)))
        r.sort(); print(p,r[:4])
