from fiber import cols
import sympy as S

def numeric_det(M,p):
    a=[r[:] for r in M];w=1
    for j in range(len(a)):
        i=next((i for i in range(j,len(a)) if a[i][j]%p),None)
        if i is None:return 0
        if i!=j:a[j],a[i]=a[i],a[j];w=-w
        q=a[j][j]%p;w=w*q%p;q=pow(q,-1,p)
        for i in range(j+1,len(a)):
            v=a[i][j]*q%p
            for s in range(j+1,len(a)):a[i][s]=(a[i][s]-v*a[j][s])%p
    return w
def dd(h,q,p,x):
    f=[(u+x*v)%p for u,v in zip(h,q)]
    return numeric_det(cols(f,p)+[cols(q,p)[-1]],p)
def interp(values,p):
    X=S.Symbol('x');f=S.Poly(0,X,modulus=p);n=S.Poly(1,X,modulus=p)
    for j,v in enumerate(values):
        a=(int(v)-int(f.eval(j)))*pow(int(n.eval(j))%p,-1,p)%p
        f+=n.mul_ground(a)
        n*=S.Poly(X-j,X,modulus=p)
    assert all((int(f.eval(j))-int(v))%p==0 for j,v in enumerate(values))
    return f
