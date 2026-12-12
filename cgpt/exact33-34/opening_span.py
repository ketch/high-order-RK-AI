"""Verify predecessor inclusions exactly for the specific opening rows used by cert2.py."""
from pathlib import Path
import sys
checks=Path(__file__).resolve().parents[2]/'realization/checks/orders20_23_exact'
sys.path.insert(0,str(checks))
source=checks/'exact_opening.py'
# Load the independently implemented exact field arithmetic and the input field elements.
environment={'__file__':str(source),'__name__':'__main__'}
exec(compile(source.read_text().split('def dot(a, b):')[0],str(source),'exec'),environment)
zero=environment['O']; rows=environment['rows']
base={7:[rows[0]]+rows[-6:-1],8:[rows[0]]+rows[-4:-1],9:[rows[0],rows[-1]],10:[rows[0]]}

def coordinate(f,i):
    return f[i] if i<len(f) else zero

def echelon(vectors):
    pivots=[]; basis=[]
    for v in vectors:
        v=reduce_vector(v,pivots,basis)
        p=next(i for i,a in enumerate(v) if not a.zero())
        inverse=v[p].inv()
        pivots.append(p); basis.append([a*inverse for a in v])
    return pivots,basis

def reduce_vector(v,pivots,basis):
    for p,row in zip(pivots,basis):
        v=[a-v[p]*b for a,b in zip(v,row)]
    return v

for grade in (8,9,10):
    basis=echelon([[coordinate(f,i) for i in range(grade)] for _,f,_ in base[grade-1]])
    for _,f,_ in base[grade]:
        shifted=[coordinate(f,i+1) for i in range(grade)]
        tests=([coordinate(f,i) for i in range(grade)],shifted,[a.div(i+1) for i,a in enumerate(shifted)])
        for v in tests: assert all(a.zero() for a in reduce_vector(v,*basis))
    print('Exact restriction, multiplication and integration inclusions into grade',grade-1,'passed.')
