"""Independent real Taylor recursion for the nonlinear IVP y'=1+(1+t)y+y^2."""
import sys
from functools import lru_cache
from pathlib import Path
from flint import arb as B, arb_mat as M, fmpq as Q, ctx
from factored import Tableau
from physical import pack,unpack,write,read

def reference(n):
    y=[Q(0)]
    for d in range(n):
        f=(d==0)+y[d]+(y[d-1] if d else 0)+sum(y[i]*y[d-i] for i in range(d+1))
        y.append(f/(d+1))
    return y

def narrow(values):
    with ctx.workprec(7168):
        return [(v+B(0)).mid() for v in values]

def run(directory,checkpoint,start,end):
    ctx.prec=12288
    S=Tableau(directory)
    # Recover the abscissae from the numerical tableau itself, once.
    n=len(S.c)
    if start==1:
        cs=[row[0] for row in S.action(M([[1]]*n))[0].tolist()]
        write(checkpoint/"nodes",list(map(pack,cs)))
        write(checkpoint/"Y0",[pack(B(0))]*n)
        write(checkpoint/"K0",[pack(B(1))]*n)
    else:
        cs=list(map(unpack,read(checkpoint/"nodes")))
    exact=reference(end)
    @lru_cache(maxsize=24)
    def stage(d):
        return list(map(unpack,read(checkpoint/f"Y{d}")))
    k=list(map(unpack,read(checkpoint/f"K{start-1}")))
    worst=B(0)
    for d in range(start,end+1):
        y,b=S.action(M([[t] for t in k]))
        err=abs(b[0,0]-B(exact[d]))
        if d<=100:
            worst=max(worst,err)
            assert err<B("1e-120"),(d,err.str(10))
        else:
            assert err>B("1e-120")
            print("First failing degree",d,"error",err.str(10))
        row=narrow([r[0] for r in y.tolist()])
        if d==end==101: break
        k=[a+c*y for a,c,y in zip(row,cs,stage(d-1))]
        for j in range(1,(d+1)//2):
            k=[r+2*a*b for r,a,b in zip(k,stage(j),stage(d-j))]
        if d%2==0:
            k=[r+a*a for r,a in zip(k,stage(d//2))]
        k=narrow(k)
        write(checkpoint/f"Y{d}",list(map(pack,row)))
        if d==end: write(checkpoint/f"K{d}",list(map(pack,k)))
    print("Taylor degrees",start,"to",end,"maximum absolute error through 100",worst.str(7),flush=True)

if __name__=="__main__":
    work=Path(sys.argv[2])
    work.mkdir(exist_ok=True)
    run(Path(sys.argv[1]),work,int(sys.argv[3]),int(sys.argv[4]))
