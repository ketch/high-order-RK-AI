"""Measure a dense exact node in the requested basis, and profile coefficient support."""
from collections import Counter
import json
from circuit_spec import HERE,C,OPS,profile,part
from identity import fmpq,fmpq_poly,Base,E,setup
from export import Field,polynomial,mul,add
def main():
    d,_=setup(C);F=Field()
    raw=json.loads((HERE/'rational_fits.json').read_text())
    num,den=[[Base(fmpq_poly([fmpq(q) for q in v]))for v in t]for t in raw[0]]
    rho=C.evaluator(['rho'],Base.coerce)({'d':d})[0]
    def sub(a,b):
        return [E(a),E(a*rho+b*d),E(-b)]
    r=F.product(sub(*num),F.inverse(sub(*den)))
    c=add([E(1)],mul([E(d)],r),-1)
    for name,x in [('r3',r),('c17',c)]:
        expr,ht,n=polynomial(x);print(name,'exact terms',n,'coefficient height digits',len(str(ht)),'flat bytes',len(expr))
    vals=profile(part(C.outputs))
    names=[f'a{i}_{j}' for i in range(1,20) for j in range(1,i)]+[f'b{i}' for i in range(1,20)]
    types=Counter('zero' if not n else ('constant in h' if max(n.degree(),m.degree())==0 else 'varying with h') for n,m in (vals[C.outputs[name]] for name in names))
    print('Modular rational-function support profile',dict(types))
if __name__=='__main__':main()
