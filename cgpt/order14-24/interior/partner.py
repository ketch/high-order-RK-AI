"""Recover the opposite projective quintic from a physical quintic at rank six."""
from math import factorial
from fractions import Fraction
from evaluate import determinant,scalar

K = [1,-27,225,-825,1485,-1287,429]

def opposite(f, w=None, p=0):
    """Use w=None for A1 and the physical repeated node for A2.

    Return coefficients in ascending degree, starting at t, up to a scalar.
    Return None if the rank, scale, or partner divisibility test fails.
    In characteristic zero the entries may be exact number-field elements
    supporting rational arithmetic and equality.
    """
    if not p:
        f = [v*Fraction(1) for v in f]
    J = lambda v: [0]+[x*scalar(Fraction(1,i+2),p) for i,x in enumerate(v)]
    T = lambda v: [0]+list(v)
    rows = [row+[0]*(7-len(row)) for row in (f,T(f),T(T(f)),J(f),T(J(f)),J(J(f)))]
    normal = [(-1)**j*determinant([row[:j]+row[j+1:] for row in rows],p) for j in range(7)]
    red = (lambda x: x%p) if p else (lambda x:x)
    if not any(normal) or red(sum(x*y for x,y in zip(normal,K))):
        return None
    gram = [[scalar(Fraction(factorial(i)*factorial(j),factorial(i+j+1)),p)
             for j in range(1,7)] for i in range(1,7)]
    # All six coefficients can be multiplied by the same determinant.
    assert determinant(gram,p)
    u = [red(determinant([row[:j]+[y]+row[j+1:] for row,y in zip(gram,normal)],p))
         for j in range(6)]
    if w is None:
        if u[0]: return None
        return [red((j+2)*v) for j,v in enumerate(u[1:])]
    z = red(1-w)
    out = [0]*5
    out[4] = u[5]
    for j in range(4,0,-1): out[j-1]=red(u[j]+z*out[j])
    return None if red(u[0]+z*out[0]) else out
