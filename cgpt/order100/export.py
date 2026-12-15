"""Evaluate the certified pivot choices in real ball arithmetic, one block at a time."""
import argparse
import json
from pathlib import Path
import construct as c
from flint import arb, arb_mat, fmpq, ctx

def pool():
    return ([fmpq(0)]+[fmpq(j,1033) for j in range(1,11)]
            +[1-fmpq(3,55),1-fmpq(328,1009)]+[fmpq(j,1049) for j in range(1,28)])

def build(side, seed):
    if side=="forward": return c.predictor(seed,10,9)[0]
    s,zeros=c.correction(pool(),10,9)
    assert zeros==[1,348]
    return s

def charts(side,seed,file):
    tape=[]
    def record(f):
        def run(a):
            result=f(a)
            tape.append(result)
            return result
        return run
    c.piv,c.gains_rank=record(c.piv),record(c.gains_rank)
    s=build(side,seed)
    file.write_text(json.dumps(tape))
    print(side,len(s.x),"stages and",len(tape),"pivot decisions")

class RealSystem(c.System):
    def __init__(self,linear):
        self.linear=linear
        self.x,self.fs,self.k,self.v,self.mask,self.moves=[],[],[],[],[],[]
        self.cache={}
        self.draw=0
        self.add(fmpq(0),65,c.ev(fmpq(0),65),66,[],[])

    def add(self,x,k,f,v,g,m):
        i=len(self.x)
        self.x.append(x); self.k.append(k); self.v.append(v); self.fs.append(f)
        self.moves.append((g,m)); self.mask.append(0)
        self.cache={key:b for key,b in self.cache.items() if key[0]>k or key[1]>v or len(b[0])==key[0]+1}
        return i

    def coefficients(self,k):
        ids,L,cols,inv=self.basis(k,0)
        assert len(cols)==k+1
        return ids,inv

def dump(x,digits):
    x=arb(x)
    assert x.is_finite()
    return x.str(digits)

def moves(side,seed,file,directory,bits):
    tape=iter(json.loads(file.read_text()))
    def pivot(a):
        cols=next(tape)
        assert type(cols)==list
        return cols
    def advances(residual):
        flag=next(tape)
        assert type(flag)==bool
        return flag
    c.piv,c.gains_rank=pivot,advances
    c.System,c.scalar,c.mat,c.point=RealSystem,arb,arb_mat,fmpq
    c.terminal_zeros=lambda s,i:[1,348]
    # The seed verifier imports tableau.py and sets a default precision.
    from tableau import assemble
    ctx.prec=bits
    s=build(side,seed)
    ids,inv=s.coefficients(48 if side=="forward" else 49)
    assert next(tape,None) is None
    digits=(bits*3)//10
    path=directory/(side+".moves")
    with path.open("w") as out:
        for x,f,(g,m) in zip(s.x,s.fs,s.moves):
            sparse=lambda w:[[i,dump(t,digits)] for i,t in w if not arb(t).is_zero()]
            print(json.dumps([str(x),dump(f[0],digits),sparse(g),sparse(m)]),file=out)
        print(json.dumps([ids,[[dump(t,digits) for t in row] for row in inv.tolist()]]),file=out)
    print(side,len(s.x),"enclosed signed predecessor rows",path.stat().st_size,"bytes")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("op",choices=["charts","moves"])
    ap.add_argument("side",choices=["forward","adjoint"])
    ap.add_argument("seed",type=Path)
    ap.add_argument("work",type=Path)
    ap.add_argument("--bits",type=int,default=8192)
    a=ap.parse_args()
    path=a.work/(a.side+".charts")
    if a.op=="charts": charts(a.side,a.seed,path)
    else: moves(a.side,a.seed,path,a.work,a.bits)
