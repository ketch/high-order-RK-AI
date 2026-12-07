"""Order test by power series in h modulo P: y' = f(y) in dimension 3, f = random polynomial of degree 3 plus random multiples of 1/(1+y_1+2y_2) and
1/((1+y_1+2y_2)(1+y_3)), so vertices with any number of children occur. The first wrong power of h must be p+1. Uses only A and b."""
from game import *
from game import _inv
@njit(cache=True)
def smul(a,b,n):
    c=np.zeros(n,dtype=np.int64)
    for i in range(n):
        if a[i]:
            for j in range(n-i): c[i+j]=(c[i+j]+a[i]*b[j])%P
    return c
@njit(cache=True)
def sinv(a,n):
    c=np.zeros(n,dtype=np.int64); i0=_inv(a[0]); c[0]=i0
    for k in range(1,n):
        s=0
        for j in range(1,k+1): s=(s+a[j]*c[k-j])%P
        c[k]=(P-s)*i0%P
    return c
@njit(cache=True)
def F(y,C,n):
    """y: 3 x n; C: 3 x 22"""
    m=np.zeros((22,n),dtype=np.int64); m[0,0]=1; k=1; m[1:4]=y; k=4
    for i in range(3):
        for j in range(i,3):
            q=smul(y[i],y[j],n); m[k]=q; k+=1
            for l in range(j,3): m[k]=smul(q,y[l],n); k+=1
    u=(y[0]+2*y[1])%P; u[0]=(u[0]+1)%P; v=y[2].copy(); v[0]=(v[0]+1)%P; m[20]=sinv(u,n); m[21]=smul(m[20],sinv(v,n),n)
    out=np.zeros((3,n),dtype=np.int64)
    for i in range(3):
        for r in range(22):
            for d in range(n): out[i,d]=(out[i,d]+C[i,r]*m[r,d])%P
    return out
@njit(cache=True)
def exact(y0,C,n):
    y=np.zeros((3,n),dtype=np.int64); y[:,0]=y0
    for d in range(1,n):
        k=F(y[:,:d],C,d); y[:,d]=k[:,d-1]*_inv(d)%P
    return y
@njit(cache=True)
def rk(A,b,y0,C,n):
    s=len(A); K=np.zeros((s,3,n),dtype=np.int64)                  # K[i] = h f(Y_i)
    for i in range(s):
        Y=np.zeros((3,n),dtype=np.int64); Y[:,0]=y0
        for j in range(i):
            if A[i,j]: Y=(Y+A[i,j]*K[j])%P
        k=F(Y,C,n); K[i,:,1:]=k[:,:n-1]
    Y=np.zeros((3,n),dtype=np.int64); Y[:,0]=y0
    for j in range(s): Y=(Y+b[j]*K[j])%P
    return Y
def series_order(A,b,p,seed=1):
    """largest q <= p+1 such that the method agrees with the solution modulo h^{q+1}"""
    rnd=np.random.default_rng(seed); C=rnd.integers(1,P,(3,22)); y0=rnd.integers(1,P,3); n=p+3
    assert not np.triu(A).any(); E=(rk(A,b,y0,C,n)-exact(y0,C,n))%P; bad=[d for d in range(n) if E[:,d].any()]; return bad[0]-1 if bad else n-1
if __name__=="__main__":
    # controls: known methods, and a changed entry. python3 series.py
    sys.path.insert(0,__file__.rsplit('/',1)[0]+'/../../quadratic/construct') if '/' in __file__ else sys.path.insert(0,'../../quadratic/construct')
    import tools; from verify_file import read
    R=lambda x:x.numerator*pow(x.denominator,-1,P)%P
    for f,p in (('order10',10),('order11',11),('order12',12),('order13',13),('order14',14)):
        s,a,b=read(f'methods/{f}.txt'); A=np.zeros((s,s),dtype=np.int64); w=np.zeros(s,dtype=np.int64)
        for (i,j),x in a.items(): A[i-1,j-1]=R(x)
        for i,x in b.items(): w[i-1]=R(x)
        q=series_order(A,w,p); lin=tools.check_order(A,w,p-1),tools.check_order(A,w,p); A[s-1,2]=(A[s-1,2]+1)%P; A[s-1,1]=(A[s-1,1]-1)%P
        print(f,"series order",q,"| caterpillar conditions of order p, p+1 (tools.check_order):",lin,"| after changing two entries of the last row (row sum kept):",series_order(A,w,p)); assert q==p and lin==(True,False)
    A=tools.known('stepanov'); v=[l for l in open(tools.ROOT+'/data/stepanov15_order10.txt') if l.strip()]
    r3,r7,al,be=tools._ROOTS; g=[1,r3,r7,r3*r7,al,be,r7*al,r7*be]; b=np.array([sum(int(x)*y for x,y in zip(l.split()[:8],g))*tools.inv(int(l.split()[8]))%P for l in v[15:30]],dtype=np.int64)
    print("Stepanov, 15 stages: series order",series_order(A,b,10))
