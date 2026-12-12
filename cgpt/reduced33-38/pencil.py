"""Certify variable preparation nodes using a real generalized eigenvalue."""
from fractions import Fraction as F
from mpmath import mp
from construct import ball, J, nonzero
from moments import nullbasis, linear

Q = ball.Q


class NoRoot(Exception):
    """The selected pencil or pivot did not certify a preparation."""


def inner(functional, polynomial):
    return sum((a*b for a,b in zip(functional,polynomial)),Q(0))


def det(matrix):
    """Interval determinant, including det([]) = 1 for a one-dimensional pencil."""
    rows = [list(row) for row in matrix]
    result = Q(1)
    for i in range(len(rows)):
        pivot = max(range(i,len(rows)),key=lambda k:abs(rows[k][i].m))
        value = rows[pivot][i]
        if i == len(rows)-1:
            return result*value
        if not nonzero(value):
            raise NoRoot('uncertain determinant pivot')
        if pivot != i:
            result = -result
            rows[i],rows[pivot] = rows[pivot],rows[i]
        result *= value
        for k in range(i+1,len(rows)):
            factor = rows[k][i]/value
            for j in range(i+1,len(rows)):
                rows[k][j] -= factor*rows[i][j]
    return result


def choices(system, degree, options, index):
    kernel = system.U(degree-1)
    k = len(kernel)
    integration = [[inner(f,J(u)) for f in options] for u in kernel]
    basis = nullbasis(integration,len(options))
    assert len(basis) == k
    functionals = [linear(w,options) for w in basis]
    left = [[inner(f,[F(0)]+u) for f in functionals] for u in kernel]
    right = [[inner(f,u) for f in functionals] for u in kernel]
    assert nonzero(det(right))

    def pencil(x):
        return [[a-x*b for a,b in zip(l,r)] for l,r in zip(left,right)]

    def midpoint(rows):
        return mp.matrix([[mp.mpf(v.m)/ball.ONE for v in row] for row in rows])

    with mp.workdps(640):
        eigenvalues = (mp.eig(midpoint(right)**-1*midpoint(left),left=False,right=False)
                       if k>1 else [midpoint(left)[0,0]/midpoint(right)[0,0]])
        guesses = (mp.re(v) for v in eigenvalues if abs(mp.im(v)) < mp.mpf('1e-100'))
        for guess in sorted(guesses,key=lambda v:abs(v-mp.mpf('0.5'))):
            y = F(mp.nstr(guess,625))
            for digits in range(600,24,-15):
                radius = F(1,10**digits)
                low,high = det(pencil(Q(y-radius))),det(pencil(Q(y+radius)))
                if nonzero(low) and nonzero(high) and low.m*high.m < 0:
                    break
            else:
                continue
            x = Q(y)
            x.r += Q(radius).mag()
            if any(not nonzero(x-c) for c in system.c):
                continue
            matrix = pencil(x)
            for i in range(k):
                column = []
                for j in range(k):
                    minor = [[v for h,v in enumerate(row) if h!=j]
                             for s,row in enumerate(matrix) if s!=i]
                    column.append((-1)**(i+j)*det(minor))
                weights = linear(column,basis)
                if nonzero(weights[index]):
                    print('Root bracket level, radius exponent',k,digits,flush=True)
                    yield x,linear([t/weights[index] for t in weights],options)
                    break
