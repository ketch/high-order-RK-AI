"""Bounded multihomogeneous Macaulay probe for the eleven-generator outer chart."""
from itertools import product, combinations_with_replacement
from pathlib import Path
import ctypes
import json
import os
import sys

import numpy as np


def monomials(degree, dimension):
    return [tuple(indices.count(i) for i in range(dimension))
            for indices in combinations_with_replacement(range(dimension), degree)]


def run(shape_degree, scalar_degree):
    data = json.loads(Path(__file__).with_name('quartic-tensors.json').read_text())['two_quartics']
    dims = (4, 4, 2, 2, 2)
    degrees = (shape_degree, shape_degree) + (scalar_degree,) * 3

    def basis(degs):
        return (sum(exps, ()) for exps in product(*(monomials(d, n) for d, n in zip(degs, dims))))

    columns = {m: i for i, m in enumerate(basis(degrees))}
    blocks = []
    count = 0
    for form in data['integer_bilinear_forms']:
        terms = [(i, j, ex, c) for j, row in enumerate(form) for i, cs in enumerate(row)
                 for ex, c in zip(data['monomial_exponents'], cs) if c]
        scalar = [max(ex[k] for _, _, ex, _ in terms) for k in range(3)]
        poly = []
        for i, j, ex, c in terms:
            m = tuple(int(l == i) for l in range(4)) + tuple(int(l == j) for l in range(4))
            for d, e in zip(scalar, ex):
                m += (d-e, e)
            poly.append((m, c % 65537))
        shifts = list(basis([d-e for d, e in zip(degrees, [1, 1, *scalar])]))
        blocks.append((shifts, poly))
        count += len(shifts)
    if 3*(count+1)*len(columns)*8 > 700*1024**2:
        raise ValueError(f"{count} by {len(columns)} exceeds the dense workspace budget")
    matrix = np.zeros((count+1, len(columns)), dtype=np.uint64)
    r = 0
    for shifts, poly in blocks:
        for h in shifts:
            for m, c in poly:
                matrix[r, columns[tuple(a+b for a,b in zip(m,h))]] = c
            r += 1
    q = (shape_degree-1, 0, 0, 1)
    target = q + q + (scalar_degree, 0) * 3
    matrix[-1, columns[target]] = 1
    red = ctypes.CDLL(os.environ['QUOTIENT_LIB']).rref
    red.argtypes = [ctypes.c_void_p, ctypes.c_long, ctypes.c_long, ctypes.c_long]
    red.restype = ctypes.c_long
    rank = red(matrix.ctypes.data, count, len(columns), 65537)
    # The first call only performs invertible row operations on the original rows.
    augmented = red(matrix.ctypes.data, count+1, len(columns), 65537)
    print('[M] double quartic degrees', degrees, 'matrix', count, 'by', len(columns),
          'rank', rank, 'with outer target', augmented, flush=True)
    if degrees == (2,2,2,2,2):
        assert (count,len(columns),rank,augmented)==(1600,2700,1503,1504)
    if augmented == rank:
        print('[M] target membership at this prime would require an exact lift')


if __name__ == '__main__':
    run(*map(int, sys.argv[1:]))
