"""Cross-check all rooted trees on the saved coefficients at a split prime."""
from fractions import Fraction
from pathlib import Path
import gzip
import json
import os
import sys

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
specializations = [(2147483579,2035304346),(2147483399,1842664286)]
prime, theta = specializations[int(sys.argv[1]) if len(sys.argv)>1 else 0]
os.environ['NLP'] = str(prime)
from check_forest_order import check

assert (441*theta**8-5880*theta**6+25816*theta**4-42784*theta**2+21904)%prime == 0
A, b = np.zeros((60,60),np.int64), np.zeros(60,np.int64)
for key, coefficients in json.loads(gzip.decompress((here/'s60-p22-exact.json.gz').read_bytes())).items():
    value = 0
    for c in reversed(coefficients):
        x = Fraction(c)
        value = (value*theta+x.numerator*pow(x.denominator,-1,prime)) % prime
    kind, *idx = key.split()
    if kind == 'a':
        i,j = map(int,idx)
        assert 1 <= j < i <= 60
        A[i-1,j-1] = value
    else:
        assert kind == 'b'
        b[int(idx[0])-1] = value
failure = check(A,b,23)
assert failure == 23
print('Homogeneous forest spans, prime',prime,'first failing order',failure)
