"""Export polynomial circuits. Coefficients are exact; determinant nodes are polynomials."""
import json
from fractions import Fraction
from itertools import combinations
from math import factorial
from pathlib import Path

class System:
    def __init__(self):
        self.nodes=[];self.memo={};self.eqs={};self.opens={};self.output={}
        self.zero=self.num(0);self.one=self.num(1)
    def node(self,*args):
        if args not in self.memo:
            self.memo[args]=len(self.nodes);self.nodes.append(args)
        return self.memo[args]
    def num(self,v):return self.node('constant',str(v))
    def var(self,name):return self.node('input',name)
    def prod(self,*v):
        if self.zero in v:return self.zero
        v=tuple(sorted(u for u in v if u!=self.one))
        if not v:return self.one
        return v[0] if len(v)==1 else self.node('multiply',*v)
    def add(self,*v):
        v=tuple(sorted(u for u in v if u!=self.zero))
        if not v:return self.zero
        return v[0] if len(v)==1 else self.node('add',*v)
    def minus(self,u,v):return self.add(u,self.prod(self.num(-1),v))
    def det(self,columns,ix):
        # Determinant is unchanged by transpose.
        return self.node('determinant',*(tuple(col[i] for i in ix) for col in columns))
    def minors(self,columns):
        return [self.det(columns,ix) for ix in combinations(range(len(columns[0])),len(columns))]
    def vec(self,name,n):return [self.var(name+str(i)) for i in range(1,n+1)]
    def pad(self,v,n):return v+[self.zero]*(n-len(v))
    def T(self,v):return [self.zero]+v
    def J(self,v):return [self.zero]+[self.prod(self.num(Fraction(1,j+2)),u) for j,u in enumerate(v)]
    def mul_linear(self,v,c,w):
        return [self.minus(self.prod(c,p),self.prod(w,q)) for p,q in zip(self.T(v),self.pad(v,len(v)+1))]
    def q2(self,f):
        T,J=self.T,self.J
        return [self.pad(v,7) for v in (f,T(f),T(T(f)),J(f),T(J(f)),J(J(f)))]
    def pair(self,f,g):
        return self.add(*(self.prod(self.num(Fraction(factorial(i)*factorial(j),factorial(i+j+1))),x,y)
                          for i,x in enumerate(f,1) for j,y in enumerate(g,1)))
    def pack(self):
        return dict(nodes=self.nodes,zero=self.eqs,nonzero_groups=self.opens,outputs=self.output)

K=[1,-27,225,-825,1485,-1287,429]
def single(branch,flag):
    S=System();h,q=S.vec('h',5),S.vec('q',5);l,c=S.var('lambda'),S.var('c')
    f=[S.add(x,S.prod(l,y)) for x,y in zip(h,q)]
    Q=S.q2(f);T,J=S.T,S.J
    normal=[S.prod(S.num((-1)**j),S.det(Q,[i for i in range(7) if i!=j])) for j in range(7)]
    kc=[S.prod(S.num(v),*([c]*j)) for j,v in enumerate(K)]
    S.eqs['scale']=[S.add(*(S.prod(u,v) for u,v in zip(normal,kc)))]
    S.opens=dict(scale=[c],linear_term=[f[0]],quintic_term=[f[4]],rank_six=normal,quartic_line=q)
    S.eqs['second_integral']=[S.det(Q+[S.pad(J(J(q)),7)],range(7))]
    if flag=='F4':
        theta=[S.prod(S.num(j),v) for j,v in enumerate(f,1)]
        S.eqs['opening']=S.minors([h,q,theta])
    else:
        S.eqs['opening']=S.minors([S.pad(v,6) for v in (h,q,T(h),T(q),J(f))])
    if branch=='A1':
        S.eqs['scale_derivative']=[S.add(*(S.prod(S.num(j*K[j]),normal[j],*([c]*(j-1)))
                                            for j in range(1,7)))]
    else:
        w=S.var('w');L=lambda v:S.mul_linear(v,c,w)
        cols=[S.pad(v,7) for v in (L(f),T(L(f)),L(J(f)),J(J(f)))]
        S.opens['independent_four']=S.minors(cols)
        S.opens['nonzero_node']=[w];S.opens['node_differs_from_one']=[S.minus(S.one,w)]
        S.eqs['node_identity']=S.minors(cols+[kc])
    S.output['physical_quintic']=[S.prod(v,*([c]*(5-i))) for i,v in enumerate(f,1)]
    return S.pack()

def joint(branch):
    S=System();f,g=S.vec('f',5),S.vec('g',5);T,J,P=S.T,S.J,S.pair
    if branch=='A1':
        eq=[];v=f
        for d in range(1,4):
            v=J(v);x=v
            for _ in range(4-d):
                eq.append(P(x,g));x=T(x)
        S.eqs['central_edge']=eq
        m=[];v=f
        for _ in range(4):m.append(P(v,g));v=T(v)
        delta=S.minus(S.prod(m[0],m[2]),S.prod(m[1],m[1]))
        sigma=S.minus(S.prod(m[0],m[3]),S.prod(m[1],m[2]))
        pi=S.minus(S.prod(m[1],m[3]),S.prod(m[2],m[2]))
        pi2=S.add(S.minus(delta,sigma),pi)
        S.opens=dict(hankel=[delta],distinct=[S.minus(S.prod(sigma,sigma),S.prod(S.num(4),delta,pi))],
                     no_zero=[pi],no_one=[pi2])
        for v,s,p,label in [(f,sigma,pi,'left'),(g,S.minus(S.prod(S.num(2),delta),sigma),pi2,'right')]:
            quad=[S.add(S.prod(delta,z),S.prod(S.num(-1),s,y),S.prod(p,x))
                  for x,y,z in zip(S.pad(v,7),S.pad(T(v),7),T(T(v)))]
            cols=[S.pad(r,7) for r in (quad,J(v),T(J(v)),J(J(v)))]
            S.eqs[label+'_K']=S.minors(cols+[[S.num(i) for i in K]])
    else:
        w=S.var('w');L=lambda v:S.mul_linear(v,S.one,w)
        S.opens['coupling']=[P(J(f),g)]
        S.eqs['central_block']=[P(v,g) for v in (L(f),L(T(f)),L(J(f)),L(T(T(f))),
                                                  L(T(J(f))),J(J(f)),T(J(J(f))),J(J(J(f))))]
    return S.pack()

def write(data,name):
    raw=json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
    path=Path(name)
    if os.environ.get('WRITE_EQUATIONS')=='1':path.write_text(raw)
    else:assert path.read_text()==raw, 'equation file differs: '+name

def export():
    from shapes import stage,in_state
    from exceptional import charts
    entries=[]
    for state,extra,L in [(s,None,None) for s in ('Ia','Ib','IIa','IIb')]+[('IIb',e,L) for L,e in charts()]:
        h,q,rc,_,_=stage(state,extra,L if L is not None else 0)
        entries.append(dict(state=state,chart=('ordinary' if not extra else 'reciprocal' if extra[1] else 'affine'),
                            variables=['a','b'],zero=[] if L is None else [str(L)],
                            nonzero=[str(v) for v in [rc]+(in_state(state) if not extra else [])],
                            h=list(map(str,h)),q=list(map(str,q))))
    assert len(entries)==10
    write(entries,'openings.json')
    for branch,number in [('A1',2),('A2',3)]:
        data=dict(branch=branch,charts='openings.json',single={f:single(branch,f) for f in ('F4','F2')},
                  joint=joint(branch),right_w='1-w' if branch=='A2' else None)
        write(data,f'branch{number}.json')

import os
if __name__=='__main__':export()
