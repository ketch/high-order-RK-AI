"""Expand the published circuit in the three-generator tower, entirely over Q.

--output writes a complete tabio file by default. --entries restricts it to a
pilot set of named entries (or cI, r3 for measuring sizes, without --output).
"""
import argparse
from pathlib import Path
import json
import sys
from circuit_spec import C, HERE, OPS, part
from fields12 import Base, Extension as E, setup, fmpq, fmpq_poly
from tower import relations

def trim(a):
    while a and a[-1]==0:a.pop()
    return a

def add(a,b,s=1):
    r=list(a)
    if len(r)<len(b):r.extend([E(0)]*(len(b)-len(r)))
    for j,v in enumerate(b):r[j]=r[j]+v if s==1 else r[j]-v
    return trim(r)

def mul(a,b):
    if not a or not b:return []
    r=[E(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x!=0:
            for j,y in enumerate(b):
                if y!=0:r[i+j]=r[i+j]+x*y
    return r

def quotrem(a,b):
    if not b:raise ZeroDivisionError
    a=a.copy();q=[E(0)]*max(0,len(a)-len(b)+1)
    if not q:return q,a
    ib=b[-1].inverse() if b[-1]!=1 else None
    while len(a)>=len(b):
        j=len(a)-len(b);c=a[-1]*ib if ib is not None else a[-1];q[j]=c
        for k,v in enumerate(b[:-1]):
            if v!=0:a[k+j]=a[k+j]-v*c
        a.pop();trim(a)
    return q,a

class Field:
    def __init__(self):
        _,_,H=relations();self.H=[E(x) for x in H]
    def product(self,a,b):
        r=mul(a,b)
        if len(r)>8:return quotrem(r,self.H)[1]
        return r
    def inverse(self,a):
        if not a:raise ZeroDivisionError
        if len(a)==1:return [a[0].inverse()]
        r0,r1=self.H,a;s0,s1=[],[E(1)]
        while len(r1)>1:
            q,rem=quotrem(r0,r1)
            r0,r1=r1,rem;s0,s1=s1,add(s0,mul(q,s1),-1)
        if not r1:raise ZeroDivisionError('nonunit')
        inv=r1[0].inverse()
        out=[v*inv for v in s1]
        assert self.product(a,out)==[E(1)]
        return out

def polynomial(v):
    terms=[]
    heights=[]
    for j,e in enumerate(v):
        for k,a in enumerate((e.a,e.b)):
            for i,q in enumerate(a.v.coeffs()):
                if not q:continue
                mon=['d'+('^'+str(i) if i>1 else '')] if i else []
                if k:mon.append('z')
                if j:mon.append('h'+('^'+str(j) if j>1 else ''))
                terms.append('*'.join([str(q),*mon]))
                heights.append(max(abs(int(q.p)),int(q.q)))
    return ('+'.join(terms) if terms else '0'),max(heights,default=1),len(heights)

def expand(names,field):
    d,z=setup(C)
    inputs={'d':[E(d)],'z':[z],'h':[E(0),E(1)]}
    used={C.outputs[name] for name in names}
    rreg=C.outputs['r3']
    for i in range(max(used),-1,-1):
        if i in used and i!=rreg and C.nodes[i][0] in OPS:used.update(C.nodes[i][1:])
    needed=sorted(used); uses={}
    if rreg in used:
        fits=json.loads((HERE/'rational_fits.json').read_text())
        num,den=[[Base(fmpq_poly([fmpq(q) for q in v])) for v in t] for t in fits[0]]
        rho=C.evaluator(['rho'],Base.coerce)({'d':d})[0]
        def sub(a,b):return [E(a),E(a*rho+b*d),E(-b)]
        rvalue=field.product(sub(*num),field.inverse(sub(*den)))
    for i in needed:
        op,*args=C.nodes[i]
        if op in OPS and i!=rreg:
            for j in args:uses[j]=uses.get(j,0)+1
    outputs={C.outputs[name] for name in names}
    vals={};inverses={}
    for i in needed:
        op,*args=C.nodes[i]
        if i==rreg:v=rvalue
        elif op=='input':v=inputs[args[0]]
        elif op=='const':v=trim([E(args[0])])
        else:
            a,b=args
            if op=='+':v=add(vals[a],vals[b])
            elif op=='-':v=add(vals[a],vals[b],-1)
            elif op=='*':v=field.product(vals[a],vals[b])
            else:
                if b not in inverses:inverses[b]=field.inverse(vals[b])
                v=field.product(vals[a],inverses[b])
            for j in args:
                uses[j]-=1
                if uses[j]==0 and j not in outputs:
                    vals.pop(j,None);inverses.pop(j,None)
        vals[i]=v
    return {name:vals[C.outputs[name]] for name in names}
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--entries',nargs='+');parser.add_argument('--output',type=Path)
    opt=parser.parse_args()
    names=opt.entries or [f'a{i}_{j}' for i in range(1,20) for j in range(1,i)]+[f'b{i}' for i in range(1,20)]
    if opt.output and any(not n.startswith(('a','b')) for n in names):parser.error('tableau output accepts only entries of A and b')
    data=expand(names,Field());body=[];heights=[];sizes=[]
    for name,v in data.items():
        expr,ht,n=polynomial(v)
        key=name[0]+' '+name[1:].replace('_',' ')
        line=key+' '+expr+'\n'
        if opt.entries:print(name,'terms',n,'height digits',len(str(ht)),'bytes',len(line))
        body.append(line);heights.append(ht);sizes.append(len(line))
    print('Entries',len(body),'body bytes',sum(sizes),'max coefficient height digits',len(str(max(heights))))
    if opt.output:
        assert all(name.startswith(('a','b')) for name in names)
        opt.output.write_text((HERE/'relations.txt').read_text()+''.join(body))
        sys.path.insert(0,str(HERE.parents[1]/'realization/checks/tools/spancheck'))
        from tabio import read_tableau
        assert read_tableau(opt.output).explicit()
if __name__=='__main__':main()
