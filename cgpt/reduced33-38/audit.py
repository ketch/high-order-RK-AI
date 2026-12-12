"""Check the first failing bush on the archived decimals, in exact rational arithmetic."""
from fractions import Fraction
from pathlib import Path
import re
import sys


def audit(filename, stages, order):
    weights = {}
    rows = [{} for _ in range(stages)]
    with filename.open() as data:
        assert data.readline().startswith(f'# Classical order {order}, {stages} explicit stages.')
        lower,upper = map(Fraction,re.search(r'next bush in \(([^,]+),([^)]+)\)',data.readline()).groups())
        for line in data:
            tag,*indices,value = line.split()
            if tag == 'a':
                i,j = map(int,indices)
                assert 1 <= j < i <= stages and j not in rows[i-1]
                rows[i-1][j] = Fraction(value)
            else:
                j, = map(int,indices)
                assert tag == 'b' and 1 <= j <= stages and j not in weights
                weights[j] = Fraction(value)
    assert len(weights) == stages
    residual = (order+1)*sum(weights[i]*sum(row.values())**order
                             for i,row in enumerate(rows,1))-1
    assert lower < residual < upper and lower*upper > 0
    print(f'{stages} stages, order-{order+1} normalized bush of printed tableau = {float(residual):.12g} (inside certified interval)')


if __name__ == '__main__':
    audit(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
