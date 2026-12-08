"""Cross-check all rooted trees on the saved coefficients at a split prime."""
from functools import lru_cache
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
# Reduce decimal integers a block at a time, including very large denominators.
def residue(digits):
    negative = digits.startswith('-')
    if negative:
        digits = digits[1:]
    width = 128
    cutoff = len(digits)%width
    result = int(digits[:cutoff] or '0')
    base = pow(10,width,prime)
    for i in range(cutoff,len(digits),width):
        result = (result*base + int(digits[i:i+width]))%prime
    return (-result if negative else result)%prime

@lru_cache(maxsize=32)
def inverse_denominator(digits):
    return pow(residue(digits),-1,prime)

A, b = np.zeros((68,68),np.int64), np.zeros(68,np.int64)
for key, coefficients in json.loads(gzip.decompress((here/'s68-p23-exact.json.gz').read_bytes())).items():
    value = 0
    for c in reversed(coefficients):
        numerator, _, denominator = c.partition('/')
        value = (value*theta + residue(numerator)*inverse_denominator(denominator or '1')) % prime
    kind, *idx = key.split()
    if kind == 'a':
        i,j = map(int,idx)
        assert 1 <= j < i <= 68
        A[i-1,j-1] = value
    else:
        assert kind == 'b'
        b[int(idx[0])-1] = value
failure = check(A,b,24)
assert failure == 24
print('Homogeneous forest spans, prime',prime,'first failing order',failure)
