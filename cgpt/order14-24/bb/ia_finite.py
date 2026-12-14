"""A proper opposite-plane cut of the complete I-alpha opening curve."""
from ia_curve import *
from scales import rat,ar
from paired import quantities
from algebra import linear_places,at_a,value
from rational import polynomial
from pathlib import Path
import os,json

def signed(row):
    return [str(x) for x in row]
def normalize(z):
    z=sp.cancel(z)
    return tuple(pol(str(v).replace('**','^')) for v in z.as_numer_denom())

def run():
    n,s,beta,P,Q,_,_=build();_,_,cs=curves();C,=cs
    inputs=list(map(normalize,[s,beta]+[n[j] for j in range(7)]))
    data={'variables':['a=normalized double node','b=normalized simple node','c=opening scale'],
          'nonzero':['a','b','a-1','b-1','a-b','c'],'local_scalar_parameters':{'s':signed(inputs[0]),'beta':signed(inputs[1])},
          'normalized_moments_n0_to_n6':[signed(x) for x in inputs[2:]],
          'scale_polynomials_ascending':[signed(P),signed(Q)],'curve':str(C),
          'opposite_plane_conditions':'paired.py: quantities, membership and trace determinant'}
    dest=Path(__file__).with_name('ia.json')
    txt=json.dumps(data,indent=2)+'\n'
    if os.getenv('EXPORT_BB')=='1':dest.write_text(txt)
    else:assert txt==dest.read_text()
    for pv in sp.primerange(1009,1200):
        p=int(pv); ar.init(p)
        for d in range(2,20):
            spec=polynomial(at_a(C,d,p),p)
            for root,m in spec.ground_roots().items():
                t=int(root)%p
                if t in (0,1,d) or m!=1:continue
                evaluate=lambda v:value(v,d,t,p)
                if any(not evaluate(v) for u,v in inputs):continue
                vals=[evaluate(u)*pow(evaluate(v),-1,p)%p for u,v in inputs]
                sigma,be,*mom=vals
                pp=polynomial(list(map(evaluate,P)),p);qq=polynomial(list(map(evaluate,Q)),p)
                if pp.degree()!=6 or not pp.nth(0) or qq.degree()!=7:continue
                common=pp.gcd(qq)
                if common.degree()!=1:continue
                c=-int(common.nth(0))%p
                ar.set_ring(ar.read('0 1'))
                f=[ar.elt(0)]+[ar.elt(sum(rat(inverse_pairing()[i,j],p)*mom[j+1]*c**(j+1)
                                         for j in range(6))%p) for i in range(6)]
                try:membership,trace=quantities(f,1-c*t,sigma)
                except ZeroDivisionError:continue
                if not any(membership) and trace:
                    print('[X] I-alpha normalized irreducible base (36,18); degrees 6,7; simple scale fibre at',
                          p,d,t,c,'membership nonzero',any(map(bool,membership)),'trace nonzero',bool(trace))
                    return
    raise ValueError('no witness')
if __name__=='__main__':run()
