"""Load the arithmetic circuit and locate candidate zero registers by finite-field specialization."""
from fractions import Fraction
from pathlib import Path
import sys
import flint
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'order12-exact'))
from operator import add, sub, mul, truediv
OPS={'+':add,'-':sub,'*':mul,'/':truediv}

class Circuit:
    def __init__(self,path):
        self.nodes=[];self.roots={};self.outputs={}
        for line in path.read_text().splitlines():
            fields=line.split()
            if not fields or fields[0].startswith('#'):continue
            op,*args=fields
            if op=='P':self.p=list(map(int,args))
            elif op=='root':self.roots[args[0]]=tuple(map(Fraction,args[1:]))
            elif op=='out':
                j=int(args[1]);assert 0<=j<len(self.nodes) and args[0] not in self.outputs
                self.outputs[args[0]]=j
            elif op in OPS:
                a,b=map(int,args);assert 0<=min(a,b) and max(a,b)<len(self.nodes)
                self.nodes.append((op,a,b))
            elif op=='const':self.nodes.append((op,Fraction(args[0])))
            elif op=='input':self.nodes.append((op,args[0]))
            else:raise ValueError(op)
    def evaluator(self,names,convert):
        indices=[self.outputs[k] for k in names];need=set(indices)
        for i in range(max(need),-1,-1):
            if i in need and self.nodes[i][0] in OPS:need.update(self.nodes[i][1:])
        nodes=[(i,*self.nodes[i]) for i in sorted(need)]
        def evaluate(values):
            vals={}
            for i,op,*args in nodes:
                if op=='input':vals[i]=values[args[0]]
                elif op=='const':vals[i]=convert(args[0])
                else:vals[i]=OPS[op](vals[args[0]],vals[args[1]])
            return [vals[i] for i in indices]
        return evaluate
C=Circuit(HERE.parent/'order12-exact/rk12_19_exact.txt')

def part(names):
    used={C.outputs[n] for n in names}
    for i in range(max(used),-1,-1):
        node=C.nodes[i]
        if i in used and node[0] in OPS: used.update(node[1:])
    return sorted(used)

def profile(ids,p=1000033,d=995262,z=169975):
    def poly(a):return flint.nmod_poly(a,p)
    I={k:poly(v) for k,v in [('d',[d]),('z',[z]),('h',[0,1])]}
    vals={}
    for i in ids:
        op,*args=C.nodes[i]
        if op=='const':
            v=Fraction(args[0]); n=poly([v.numerator*pow(v.denominator,-1,p)%p]); m=poly([1])
        elif op=='input': n,m=I[args[0]],poly([1])
        else:
            (a,b),(c,e)=[vals[j] for j in args]
            if op=='+':n,m=a*e+c*b,b*e
            elif op=='-':n,m=a*e-c*b,b*e
            elif op=='*':n,m=a*c,b*e
            else:n,m=a*e,b*c
            assert m
            g=n.gcd(m); n,m=n//g,m//g
            t=m.leading_coefficient(); n,m=n/t,m/t
        vals[i]=n,m
    return vals
