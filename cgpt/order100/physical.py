"""Enclose the two physical blocks using unit lower triangular signed-row matrices."""
import json
import pickle
import sys
from pathlib import Path
from flint import arb as B, arb_mat as BM, fmpq as Q,ctx

BLOCK=24
ctx.threads=1
ctx.prec=8192

# Binary intermediate files contain only Python integers and tuples. Each ball
# stores dyadic midpoint and radius, including the radius of the rounded input.
def pack(x):
    if x.is_zero(): return 0
    return tuple(map(int,x.mid().man_exp())),tuple(map(int,x.rad().man_exp()))
def unpack(x):
    return B(*x) if x else B(0)
def write(path,obj):
    with path.open("wb") as f: pickle.dump(obj,f,protocol=5)
def read(path):
    with path.open("rb") as f: return pickle.load(f)
def encode(rows):
    return [[pack(x) for x in r] for r in rows]
def decode(rows):
    return [[unpack(x) for x in r] for r in rows]

def signed(base):
    xs=[]; R=[]; z=[]; g=[]; origin=B(0)
    with base.with_suffix(".moves").open() as f:
        for l in f:
            rec=json.loads(l)
            if len(rec)==2:
                ids,inv=rec
                break
            x,f0,gg,m=rec
            x=Q(x); i=len(xs)
            mm=[B(0) for _ in xs]
            for j,w in m:
                w=B(w)
                for h,a in enumerate(R[j]):
                    if not a.is_zero(): mm[h]+=w*a
            for j,y in enumerate(xs):
                if y==x: assert mm[j].is_zero()
                elif not mm[j].is_zero(): mm[j]*=B(1/(x-y))
            zz=B(f0)+sum((a*b for a,b in zip(mm,z) if not a.is_zero()),origin)
            if base.name=="forward": assert not zz.contains(0)
            xs.append(x); z.append(zz); R.append([-a for a in mm]+[B(1)])
            g.append([(j,pack(B(w))) for j,w in gg])
    write(base.with_suffix(".signed"),(encode(R),g,ids,encode([[B(w) for w in row] for row in inv])))
    write(base.with_suffix(".nodes"),([str(x) for x in xs],[pack(w) for w in z],encode([R[-1]])[0]))
    print(base.name,len(xs),"signed rows; all required normalizations enclosed",flush=True)

def solve_unit(R,lo,rhs):
    """Forward substitution in two blocks; exploit the known unit diagonal."""
    n=len(rhs)
    if n<=12:
        for i in range(n):
            for j in range(i):
                a=R[lo+i][lo+j]
                if not a.is_zero():
                    rhs[i]=[b-a*w for b,w in zip(rhs[i],rhs[j])]
        return rhs
    cut=n//2
    top=solve_unit(R,lo,rhs[:cut])
    coupling=BM([r[lo:lo+cut] for r in R[lo+cut:lo+n]])*BM(top)
    lower=(BM(rhs[cut:])-coupling).tolist()
    return top+solve_unit(R,lo+cut,lower)

def columns(base,start,stop):
    packed,g,ids,inv=read(base.with_suffix(".signed"))
    R=decode(packed); del packed
    inv=BM(decode(inv))
    G=BM(len(R),len(R))
    for j,move in enumerate(g):
        for h,w in move: G[j,h]=G[j,h]+unpack(w)
    for pos in range(start,min(len(R),stop),BLOCK):
        end=min(len(R),pos+BLOCK)
        r=[(row[pos:end]+[B(0)]*(end-pos))[:end-pos] for row in R]
        H=inv*BM([r[j] for j in ids])
        A=solve_unit(R,0,(G*BM(r)).tolist())
        write(base.with_suffix(f".cols{pos}"),(encode(A),encode(H.tolist())))
    print(base.name,"physical columns",start,min(stop,len(R)),flush=True)

if __name__=="__main__":
    base=Path(sys.argv[2])
    if sys.argv[1]=="signed": signed(base)
    else: columns(base,*map(int,sys.argv[3:]))
