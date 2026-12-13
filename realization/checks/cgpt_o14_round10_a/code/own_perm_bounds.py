"""Own check: lower bounds for v(h) from component bounds (round-9 scale-zero table, round-10 origin).

h = det[U, M, lU, lM, HU, HM] (rows = slots 1..6). Given lower bounds o_j for v(U_j) (j=1..6),
and v(cT) = vw, derive bounds for every entry from the definitions (slot 0 = A.V has order >= min o)
and take the minimum over permutations of the entry-bound sums.
"""
from itertools import permutations
def bounds(o, vw):
    o = [None] + list(o); m0 = min(o[1:])
    U = o[:]
    M = [None] + [min(vw + (U[j-1] if j > 1 else m0), U[j]) for j in range(1, 7)]
    def ell(V, v0): return [None] + [V[j-1] if j > 1 else v0 for j in range(1, 7)]
    def H(V, v0):   return [None, v0, v0] + [V[j-2] for j in range(3, 7)]
    mU, mM = min(U[1:]), min(M[1:])
    cols = [U, M, ell(U, mU), ell(M, mM), H(U, mU), H(M, mM)]
    best = min(sum(cols[c][r + 1] for r, c in enumerate(perm)) for perm in permutations(range(6)))
    return best, M
for name, o, claim_raw, claim_loc in [('122 (n1 != 0)', (0, 1, 2, 3, 4, 5), 9, 9),
                                      ('80 (n1 = 0, n2 != 0)', (2, 1, 2, 3, 4, 5), 11, 5),
                                      ('24 (n1 = n2 = 0)', (3, 4, 2, 3, 4, 5), 15, 3)]:
    b, M = bounds(o, 1)     # c is the parameter (order 1), T regular (order >= 0)
    m = min(o)
    print(f'{name}: o = {o}, M bounds {M[1:]}, min permutation sum {b} (claimed raw {claim_raw}), minus 6m = {b - 6*m} (claimed {claim_loc})')
    assert b == claim_raw and b - 6*m == claim_loc
# origin: v(c) = -2, v(k) = v(X) = v(T) = 3, n_j orders 3(j+1-max(0,j-4))
vn = [3*(j + 1 - max(0, j - 4)) for j in range(1, 7)]
o = [-2*(j - 1) + vn[j-1] for j in range(1, 7)]
b, M = bounds(o, -2 + 3)
print('origin: v(U_j) >=', o, 'M bounds', M[1:], 'min permutation sum', b, '(claimed v(h) >= 36)')
assert o == [6, 7, 8, 9, 7, 5] and b >= 36
# the six other cubic branches: c^{-9} h has integral entries (exponent count)
print('scaling exponent for the six cubic branches:', sum(1 - j for j in range(1, 7)) + 2*1 + 2*2, '(claimed -9)')
