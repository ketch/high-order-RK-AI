"""Check quadrature through degree 99 using only the archived decimal coefficients."""
import sys
from flint import arb, ctx

ctx.prec=8192
ctx.threads=1
size=769
def read(file):
    c=[]; b=[]
    with open(file) as lines:
        records=(l.split() for l in lines if l.strip() and not l.startswith("#"))
        for i in range(size):
            ci=arb(0)
            for j in range(i):
                tag,ii,jj,w=next(records)
                assert (tag,int(ii),int(jj))==("a",i+1,j+1)
                ci+=arb(w)
            c.append(ci)
        for j in range(size):
            tag,jj,w=next(records)
            assert (tag,int(jj))==("b",j+1)
            b.append(arb(w))
        assert next(records,None) is None
    return c,b

if __name__=="__main__":
    c,b=read(sys.argv[1])
    w=b[:]; worst=arb(0)
    for k in range(101):
        defect=(k+1)*sum(w,arb(0))-1
        if k<100:
            assert abs(defect)<arb("1e-200"),(k,defect)
            if abs(defect)>worst: worst=abs(defect)
        w=[a*x for a,x in zip(w,c)]
    print("All 100 quadrature residuals below 1e-200 from the decimal file and c=A1.")
    print("Largest observed quadrature residual =",worst.str(7))
    print("Order-101 bush defect =",defect.str(10))
