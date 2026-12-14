"""Exact ordinary two-end circuit on one pair of affine node pivots.
All coefficients written to msolve are standard residues. Nonzero vectors have
an affine witness for their nonzero span, so solutions project onto the guarded set.
"""
import argparse
import ast
from fractions import Fraction
from itertools import combinations,permutations
import json
from pathlib import Path
from sympy.polys.rings import ring
from sympy import QQ

parser=argparse.ArgumentParser()
parser.add_argument('left',choices=['Ib','IIa','IIb'])
parser.add_argument('right',choices=['Ib','IIa','IIb'])
parser.add_argument('lp',type=int);parser.add_argument('rp',type=int)
parser.add_argument('--prime',type=int,default=1000003)
args=parser.parse_args()
data=json.loads(Path(__file__).resolve().parents[1].joinpath('systems.json').read_text())
assert [args.left,args.right] in data['state_pairs']
spec={o['state']:o for o in data['opening'] if o['chart']=='ordinary'}
ends=[('l',args.left,args.lp),('r',args.right,args.rp)]
base=['a','b','c','D','T','s','beta','y','z','n0','J1']
for stem in ['n','f','u']:base.extend(stem+str(i) for i in range(1,7))
names=[side+v for side,_,_ in ends for v in base]
for side,st,pivot in ends:
    names.extend(side+'q'+str(i) for i in range(len(spec[st]['nonzero_vector'])))
    names.extend(side+'v'+str(i) for i in range(15))
    names.extend(side+'i'+str(i) for i in range(4))
names.append('spectral')
R,*generators=ring(','.join(names),QQ)
variables=dict(zip(names,generators));eqs=[]
def parse(expr,bindings):
    def walk(v):
        if isinstance(v,ast.Constant):return Fraction(v.value)
        if isinstance(v,ast.Name):return bindings[v.id]
        if isinstance(v,ast.UnaryOp) and isinstance(v.op,ast.USub):return -walk(v.operand)
        l=walk(v.left);r=walk(v.right)
        if isinstance(v.op,ast.Add):return l+r
        if isinstance(v.op,ast.Sub):return l-r
        if isinstance(v.op,ast.Mult):return l*r
        if isinstance(v.op,ast.Div):return l/r
        if isinstance(v.op,ast.Pow):return l**int(r)
        raise ValueError(v)
    return walk(ast.parse(expr.replace('^','**'),mode='eval').body)
def product(values):
    q=R.one
    for v in values:q*=v
    return q
def det3(m):
    return sum((-1)**sum(perm[i]>perm[j] for i,j in combinations(range(3),2))*product(m[i][perm[i]] for i in range(3)) for perm in permutations(range(3)))
for side,st,piv in ends:
    env={key:variables[side+key] for key in base};ev=lambda expr:parse(expr,env)
    env['theta']=env['n0'];opening=spec[st]
    for i,expr in enumerate(opening['n1_to_n6'],1):eqs.append(env['n'+str(i)]-ev(expr))
    single=data['single']
    for name,expr in single['definitions'].items():
        if name!='n0':eqs.append(env[name]-ev(expr))
    eqs.extend(ev(expr) for expr in opening['zero']+single['zero'])
    n=[env['n'+str(i)] for i in range(7)]
    choices=[(4,5,6)] if st!='IIb' else [tuple(j for j in (3,4,5,6) if j!=omit) for omit in (3,4,5,6)]
    triple=choices[piv];assert 0<=piv<len(choices)
    d=env['D']
    mat=[[j*((j-1)*d*n[j-2]-(j+1)*n[j-1]),j*d*n[j-1]-(j+1)*n[j],-n[j]] for j in triple]
    # Splitting the scalar saturation into four groups bounds the degrees.
    groups=[opening['nonzero']+opening['additional_nonzero'],single['nonzero'],['D','T']]
    for j,group in enumerate(groups):eqs.append(variables[side+'i'+str(j)]*product(ev(v) for v in group)-1)
    eqs.append(variables[side+'i3']*det3(mat)-1)
    for prefix,vec in [('q',opening['nonzero_vector']),('v',single['nonzero_vector'])]:
        eqs.append(sum(variables[side+prefix+str(j)]*ev(v) for j,v in enumerate(vec))-1)
env={}
for s,t in [('f','lf'),('u','lu'),('g','rf'),('v','ru')]:
    for j in range(1,7):env[s+str(j)]=variables[t+str(j)]
env.update({s:variables[t] for s,t in [('y','ly'),('z','lz'),('Y','ry'),('Z','rz')]})
for j,expr in enumerate(data['joint']['zero']):
    if j%3!=2 or j==2:eqs.append(parse(expr,env))
eqs.append(variables['spectral']*product(parse(v,env) for v in data['joint']['nonzero'])-1)
def output(e):
    terms=[]
    for mon,c in R(e).terms():
        r=(int(c.numerator)*pow(int(c.denominator),-1,args.prime))%args.prime
        if not r:continue
        factors=[name if k==1 else name+'^'+str(k) for name,k in zip(names,mon) if k]
        if r!=1 or not factors:factors.insert(0,str(r))
        terms.append('*'.join(factors))
    return '+'.join(terms)
polys=[s for e in eqs if (s:=output(e))]
print(','.join(names));print(args.prime);print(',\n'.join(polys))
