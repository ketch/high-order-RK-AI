"""Independently check the reported next-order obstruction with integer endpoints."""
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UNIT = 10**200

def multiply(a, b):
    products = [x*y for x in a for y in b]
    return min(products)//UNIT, -((-max(products))//UNIT)

def check(order, stages, filename, rel, sign):
    nodes = [[0,0] for _ in range(stages)]
    weights = [None]*stages
    seen = set()
    for line in filename.read_text().splitlines():
        fields = line.split()
        if not fields or fields[0].startswith('#'):
            continue
        key, index = fields[0], int(fields[1])-1
        assert 0 <= index < stages
        v = Fraction(fields[-1])
        error = max(abs(v),1)*rel
        endpoints = ((v-error)*UNIT, (v+error)*UNIT)
        lo, hi = endpoints[0].__floor__(), endpoints[1].__ceil__()
        if key == 'a':
            col = int(fields[2])-1
            assert 0 <= col < index and (index,col) not in seen
            nodes[index][0] += lo
            nodes[index][1] += hi
            seen.add((index,col))
        else:
            assert key == 'b' and weights[index] is None
            weights[index] = lo,hi
    assert len(seen) == stages*(stages-1)//2 and all(weights)
    powers = [(UNIT,UNIT)]*stages
    for k in range(order+1):
        terms = [multiply(w,t) for w,t in zip(weights,powers)]
        lo = (k+1)*sum(x for x,_ in terms)-UNIT
        hi = (k+1)*sum(x for _,x in terms)-UNIT
        if k < order:
            assert lo <= 0 <= hi,(filename,k,lo,hi)
        else:
            assert (lo > 0 if sign == 1 else hi < 0)
            print(filename.name, 'next bush integer endpoints / 10^200:', lo, hi)
        powers = [multiply(t,c) for t,c in zip(powers,nodes)]

if __name__ == '__main__':
    previous={29: 'certify29/data/out29s',30: 'certify30/data/out30'}
    for p,s,name,exponent,sign in [
        (28,88,'b28w_1',131,-1),(29,94,None,145,-1),
        (30,100,None,145,1),(31,107,'j31P_94',88,1),
        (32,115,'Z32s_120',88,1),(32,115,'Z32s_231',88,-1),
    ]:
        path = HERE/'tableaux'/f's{s}_p{p}_exact{name}.txt' if name else ROOT/'realization'/previous[p]/'tableau.txt'
        check(p,s,path,Fraction(1,10**exponent),sign)
