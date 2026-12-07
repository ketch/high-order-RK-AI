"""SDIRK methods for linear problems, by joining two systems of sdirk.py.  python3 sdirk_linear_table.py PMIN PMAX
All words are tested through the closure of the stacked columns; order p+1 must fail."""
from sdirk import *; from joining import join
def method(p,mode,g,seeds=range(1,200)):
    e2=(p-2)//2; e1=p-2-e2
    def f(sd):
        A1=build(e1,g,sd,mode).matrix(); At=build(e2,g,sd+1000,mode).matrix(); return join(A1,At,p)
    return attempt(f,seeds)
if __name__=="__main__":
    g=inv(7)
    for p in range(int(sys.argv[1]),int(sys.argv[2])+1):
        q=(p+1)//2; lower=q*(q+1)//2 if p%2==0 else (q*q+1)//2; row=[]
        for mode in ('optimal','rational'):
            (A,b),sd=method(p,mode,g); o=linear_order(A,b,p); assert o==p and (np.diag(A)==g).all() and len(A)>=lower; row.append((len(A),sd))
        print("p %d  lower bound (invertible diagonal) %d  optimal %d  rational %d  seeds %s"%(p,lower,row[0][0],row[1][0],[r[1] for r in row]),flush=True)
