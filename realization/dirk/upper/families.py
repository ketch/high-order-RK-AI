"""dim E_k and admissibility for extrapolation of simple one-step methods with step sizes 1/1,...,1/g, each chain long enough.  python3 families.py"""
from core import *
def chain(h,L,kind):
    A=np.zeros((L,L),dtype=DT)
    for i in range(L):
        for j in range(i+1):
            if kind=='implicit Euler': a=h
            elif kind=='midpoint': a=h if j<i else h*inv(2)
            elif kind=='trapezoidal': a=0 if i==0 else (h*inv(2) if j in (0,i) else h)
            A[i,j]=a%P
    return A
def direct_sum(Bs):
    n=sum(map(len,Bs)); A=np.zeros((n,n),dtype=DT); k=0
    for B in Bs: A[k:k+len(B),k:k+len(B)]=B; k+=len(B)
    return A
if __name__=="__main__":
    K=9
    for kind in ('implicit Euler','midpoint','trapezoidal'):
        print(kind)
        for g in range(1,K+2):
            A=direct_sum([chain(inv(l),K+2,kind) for l in range(1,g+1)]); pr=profile(A,K); adm=[j for j,(d,a) in enumerate(pr) if a]
            print("  g=%d dim E_k:"%g,[d for d,_ in pr]," admissible at k <=",max(adm)); assert adm==list(range(len(adm)))
            if len(adm)==K+1: break
    print("floor((k+2)^2/4):",[(k+2)**2//4 for k in range(K+1)],"   (k+1)(k+2)/2:",[(k+1)*(k+2)//2 for k in range(K+1)])
    # extrapolated midpoint rule: order 2q with q(q+1)/2 stages
    for q in range(1,6):
        hs=[inv(l) for l in range(1,q+1)]; A=direct_sum([chain(h,l,'midpoint') for l,h in enumerate(hs,1)]); w=[]
        for l in range(1,q+1):
            x=1
            for m in range(1,q+1):
                if m!=l: x=x*l*l%P*inv(l*l-m*m)%P
            w.append(x)
        b=np.concatenate([np.full(l,w[l-1]*hs[l-1]%P,dtype=DT) for l in range(1,q+1)]); print("midpoint extrapolation q=%d stages %d: linear order %d, series order %d, failing trees"%(q,len(A),linear_order(A,b,2*q),series_order(A,b,2*q)),tree_failures(A,b,min(2*q+1,9)))
