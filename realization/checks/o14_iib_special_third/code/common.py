"""Shared helpers: load candidate data, build algebra points, Jacobians, unit tests (own code)."""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from alg import Algebra, Elt, Jet, det_berkowitz, pgcd, is_squarefree, trim, pmul  # noqa: E402
import eqs  # noqa: E402

P = 1000003
VARS = ['k', 'X', 'D', 'T', 's', 'b', 'c']


def log(*a):
    print(*a, flush=True)


def load_candidates(name, path=None):
    """Read ChatGPT's centres.json (candidate data only; nothing of it is trusted)."""
    if path is None:
        path = os.environ.get('CENTRES_JSON')
    with open(path) as f:
        d = json.load(f)
    return [np.array(v, dtype=np.int64) for v in d[name]]


def poly_in(A, name, vals):
    one = vals[0] * 0 + 1
    return eqs.evalpoly(eqs.P()[name], vals, one)


def E_coeffs(A, kk, XX):
    return [poly_in(A, 'E%d' % i, (kk, XX)) for i in range(4)]


def u_coeffs(A, kk, XX):
    return [poly_in(A, 'u%d' % i, (kk, XX)) for i in range(3)]


def unit(x, what=''):
    if not x.is_unit():
        raise AssertionError('not a unit: ' + what)


def units_ideal(xs):
    """True if the elements generate the unit ideal of the (etale) algebra."""
    A = xs[0].A
    g = A.h
    for x in xs:
        g = pgcd(g, x.a, A.p)
        if len(g) == 1:
            return True
    return len(g) == 1


def jacobian(fun, point, A):
    """fun(list of 7 ring values) -> list of equations.  Returns matrix of partials (eqs x vars)."""
    zero = A.elt(0)
    jets = [Jet(v if isinstance(v, Elt) else A.elt(v), {i: A.elt(1)}) for i, v in enumerate(point)]
    out = fun(jets)
    return [[(e.d(i, zero) if isinstance(e, Jet) else zero) for i in range(len(point))] for e in out], \
        [e.v if isinstance(e, Jet) else e for e in out]


def minor(M, rows, cols, A):
    sub = [[M[i][j] for j in cols] for i in rows]
    return det_berkowitz(sub, A.elt(1), A.elt(0))
