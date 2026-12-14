"""Export triangular polynomial circuits for the normalized seven B state pairs."""
from shape import base, stage
from exceptional import charts
from paired import K
from scales import inverse_pairing
from fractions import Fraction
from math import factorial
from pathlib import Path
import json, os

def product(left,right,coefficient,shift=0):
    return '+'.join(f'({coefficient(i,j)})*{left}{i}*{right}{j}' for i in range(1,7) for j in range(1,7))

def system():
    opening=json.loads((base/'interior/openings.json').read_text())
    cases=[(s,None,None) for s in ['Ia','Ib','IIa','IIb']]
    cases += [('IIb',L,exc) for L,exc in charts()]
    for chart,(st,L,exc) in zip(opening,cases,strict=True):
        h,q,rc,n,ep=stage(st,exc)
        assert chart['state']==st and chart['h']==list(map(str,h)) and chart['q']==list(map(str,q))
        chart['n1_to_n6']=list(map(str,n))
        chart['nonzero_vector']=chart['q'][:4]
        xx=exc[0](None,None,None)[1] if exc else None
        chart['additional_nonzero']=[]
        if st.endswith('b'):
            xx=str(xx) if exc else ('a' if st=='Ib' else 'b')
            chart['additional_nonzero']=['D-('+xx+')','T-('+xx+')']
        # In alpha no formula for the stage-nine node is needed.
    I=inverse_pairing()
    define={f'f{i+1}':'+'.join(f'({I[i,j]})*c^{j+1}*n{j+1}' for j in range(6)) for i in range(6)}
    define.update({'theta':'+'.join(f'f{i}/({(i+1)*(i+2)})' for i in range(1,7)),
                   'J1':'+'.join(f'f{i}/{i+1}' for i in range(1,7)), 'y':'1-c*D','z':'1-c*T',
                   'n0':'theta'})
    for i in range(1,7):
        next_f=f'-z*{i+1}*f{i+1}' if i<6 else ''
        define[f'u{i}']=f'({i}+s)*f{i}{next_f}+z*f1*({(i+1)*K[i+1]})'
    rows=[f'{j*(j-1)}*D*T*n{j-2}+{j}*(D*s-{j+1}*(D+T))*n{j-1}+({j+1}*({j+2}-s)-beta)*n{j}' for j in range(2,7)]
    rows+=['D*(c*T*J1+(s-2)*theta+(1-c*T)*f1/56)-2*T*theta-(2*(s-3)+beta)*n1']
    pairs=[['Ia','IIb'],['Ib','Ib'],['Ib','IIa'],['Ib','IIb'],['IIa','IIa'],['IIa','IIb'],['IIb','IIb']]
    B=lambda i,j:Fraction(factorial(i)*factorial(j),factorial(i+j+1))
    joint=[]
    for l in ('f','u'):
        for r in ('g','v'):
            for coef in [B, lambda i,j:B(i+1,j),lambda i,j:B(i+1,j)/(i+1)]:
                joint.append(product(l,r,coef))
    return {'syntax':'Rational arithmetic; ^ denotes integer power. All zero expressions vanish. Every nonzero vector has at least one nonzero component.',
            'state_pairs':pairs,'opening':opening,'single':{'variables':['a','b','c','D','T','s','beta'],
            'bind':'n1,...,n6 from the opening. X is the adjacent stage-nine node in opening units.',
            'definitions':define,'zero':rows,'nonzero':['c','D-T','f1','u1'],
            'nonzero_vector':[f'f{i}*u{j}-f{j}*u{i}' for i in range(1,7) for j in range(i+1,7)]},
            'joint':{'bind':'Independent copies of single. Right f,u,y,z renamed g,v,Y,Z.',
                     'zero':joint,'nonzero':['1-y-Y','1-y-Z','1-z-Y','1-z-Z']},
            'elimination':{'Ia':'ia.json','Ib':'backward.py: setup, singular_b.py, verticals.py, pencil_lines.py, zero.py',
                           'IIa':'backward.py: setup, singular_b.py, verticals.py, pencil_lines.py, zero.py',
                           'IIb':'iib_shape.py, ordinary_rank.py, singular_ordinary.py, exceptional_rank.py, exceptional_elim.py, quadratic.py',
                           'opposite_cut':'paired.py: quantities (four-row kernel, invertible two-by-two H, scalar determinant)'}}
if __name__=='__main__':
    data=system()
    out=Path(__file__).with_name('systems.json');s=json.dumps(data,indent=2)+'\n'
    if os.getenv('EXPORT_BB')=='1':out.write_text(s)
    else:assert s==out.read_text()
    print('[X] seven pairs, ten normalized opening charts, six scalar rows and twelve mutual moments reproduced')
