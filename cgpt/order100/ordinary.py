"""Write the enclosed ordinary tableau in column blocks, limiting peak memory."""
import sys
from decimal import Decimal, Inexact, localcontext
from math import factorial
from pathlib import Path
from flint import arb as B, arb_mat as BM, fmpq as Q, fmpq_mat as QM,ctx
from physical import read,decode,unpack,BLOCK
from export import pool

N,L,FIRST,TOTAL=380,360,409,769
ctx.threads=1
ctx.prec=6144
TOL=B("1e-180")

def decimal(ball):
    if ball.is_zero() or abs(ball)<TOL/10: return "0"
    dec=ball.mid().str(192,radius=False)
    assert abs(ball-B(dec))<TOL/4*max(B(1),abs(B(dec))), (ball.str(8),ball.rel_accuracy_bits(),ball.rad().str(6),dec[:20])
    return dec

def write_values(out,row,first,vals):
    for j,v in enumerate(vals,first):
        if row<TOTAL and j>=row:
            assert v.contains(0)
            continue
        if row==TOTAL:
            d="0" if abs(v)<B("1e-260") else v.mid().str(720,radius=False)
            assert abs(v-B(d))<B("1e-249")
            assert abs(v-B(d))<TOL/4*max(B(1),abs(B(d)))
        else:
            d=decimal(v)
        if d!="0": print(row,j,d,file=out)

def nodes(work,side):
    xs,z,r=read((work/side).with_suffix(".nodes"))
    return list(map(Q,xs)),list(map(unpack,z)),list(map(unpack,r))

def V(xs,k):
    return QM([[x**j for j in range(k)] for x in xs])

def correction_scales(work,p):
    nodes2,z,r=nodes(work,"adjoint")
    X=[1-x for x in nodes2]
    scales=[]
    for x,w in zip(X,r):
        pi=Q(1)
        for y in p: pi*=x-y
        if pi:
            assert not w.contains(0)
            scales.append(w/B(pi))
        else:
            assert w.is_zero()
            scales.append(B(1))
    return X,z,scales

def forward(work,start):
    p=pool()
    X,z2,scales=correction_scales(work,p)
    _,z,_=nodes(work,"forward")
    if start<N:
        A,H=map(decode,read(work/f"forward.cols{start}"))
        for i,row in enumerate(A):
            for j,w in enumerate(row,start): row[j-start]=w*z[j]/z[i]
        B0=[[w*z[j]/(k+1) for j,w in enumerate(row,start)] for k,row in enumerate(H)]
    else:
        width=min(BLOCK,FIRST-start)
        A=[[B(0)]*width for _ in range(N)]
        B0=[[B(0)]*width for _ in range(49)]
    width=len(B0[0])
    B0=BM([[B(0)]*width]+B0)
    ids=[0]+list(range(370,380))
    marks=p[:len(ids)]
    gap=BM(V(marks,len(marks)).inv())*(BM([A[i] for i in ids])-BM(V(marks,50))*B0)
    for i in range(len(ids)):
        for j in range(width): B0[i,j]+=gap[i,j]
    A+=(BM(V(p[len(ids):],50))*B0).tolist()
    db=BM([[B0[i+1,j]*(i+1) for j in range(width)] for i in range(49)])
    selector=BM(len(p),width)
    for i,j in enumerate(ids+list(range(N,FIRST))):
        if start<=j<start+width: selector[i,j-start]=1
    F=selector-BM(V(p,49))*db
    lag=V(p,len(p)).inv()
    Lags=BM(V(X,len(p))*lag)
    G=-BM(V(X,49))*db-Lags*F
    for i,s in enumerate(scales):
        for j in range(width): G[i,j]*=s
    W=QM([[Q(factorial(i)*factorial(k),factorial(i+k+2)) for k in range(len(p))] for i in range(50)])*lag
    WF=BM(W)*F
    Y=BM(V(X,50))*B0
    with (work/f"forward.stripe{start}").open("w") as out:
        for i,row in enumerate(A): write_values(out,i,start,row)
        for pos in range(0,L,BLOCK):
            col,coef=map(decode,read(work/f"adjoint.cols{pos}"))
            add=BM(col).transpose()*G+BM(coef).transpose()*WF
            for i in range(add.nrows()):
                a=pos+i
                write_values(out,TOTAL-1-a,start,[Y[a,j]+add[i,j]/scales[a] for j in range(width)])
        integral=QM([[Q(1,i+1) for i in range(len(p))]])*lag
        # The quadrature is exact on D=Y' of degree 48. The difference from
        # its interpolant is pi times a polynomial of degree at most eight.
        omega=BM([[a*b for a,b in zip(z2,scales)]])
        b=(BM(integral)-omega*Lags)*selector
        write_values(out,TOTAL,start,b.tolist()[0])

def right(work):
    _,z,scales=correction_scales(work,pool())
    with (work/"right.stripe").open("w") as out:
        for pos in range(0,L,BLOCK):
            raw,_=read(work/f"adjoint.cols{pos}")
            col=decode(raw)
            for j in range(len(col[0])):
                i=j+pos
                write_values(out,TOTAL-1-i,FIRST,[col[k][j]*scales[k]/scales[i] for k in reversed(range(L))])
        write_values(out,TOTAL,FIRST,[z[k]*scales[k] for k in reversed(range(L))])

def merge(work,dest):
    # Sparse stripe entries use global zero-based indices. Output is one-based.
    table=[{} for _ in range(TOTAL+1)]
    for file in [work/f"forward.stripe{i}" for i in list(range(0,N,BLOCK))+list(range(N,FIRST,BLOCK))]+[work/"right.stripe"]:
        for line in file.open():
            i,j,d=line.split(); i,j=int(i),int(j)
            assert j not in table[i]
            table[i][j]=d
    xs=nodes(work,"forward")[0]+pool()[11:]+[1-x for x in reversed(nodes(work,"adjoint")[0])]
    assert len(xs)==TOTAL
    # Balance each decimal row at its largest entry. Keep the extra digits only
    # there, so tabulation preserves the abscissae even under severe cancellation.
    with localcontext() as dc:
        dc.prec=5500
        for x,row in zip(xs,table):
            if not row:
                assert x==0
                continue
            with localcontext() as rounding:
                rounding.prec=880
                target=(Decimal(int(x.numerator))/Decimal(int(x.denominator))).quantize(Decimal("1e-850"))
            dc.clear_flags()
            values={j:Decimal(d) for j,d in row.items()}
            delta=target-sum(values.values())
            j=max(values,key=lambda t:abs(values[t]))
            adjusted=values[j]+delta
            assert not dc.flags[Inexact]
            assert abs(delta)<Decimal("1e-182")*max(Decimal(1),abs(adjusted))
            assert adjusted-values[j]==delta
            row[j]=str(adjusted.normalize())
    with dest.open("w") as f:
        print("# Rational explicit RK method of classical order 100 in 769 stages; cgpt/order100/README.md",file=f)
        print("# Each printed v satisfies |v-exact| < 1e-180 max(1,|v|). The same bound holds for zeros.",file=f)
        print("# Row sums agree with the prescribed abscissae within 1e-850; each weight has absolute error below 1e-249.",file=f)
        for i,row in enumerate(table):
            for j in range(i if i<TOTAL else TOTAL):
                print(f"a {i+1} {j+1}" if i<TOTAL else f"b {j+1}",row.get(j,"0"),file=f)
    print(dest, dest.stat().st_size, "bytes",flush=True)

if __name__=="__main__":
    work=Path(sys.argv[2])
    if sys.argv[1]=="forward":
        for start in map(int,sys.argv[3:]):
            forward(work,start)
            print("Enclosed ordinary columns starting at",start,flush=True)
    elif sys.argv[1]=="right": right(work)
    else: merge(work,Path(sys.argv[3]))
