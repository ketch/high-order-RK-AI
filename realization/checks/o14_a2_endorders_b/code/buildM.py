"""Build the 70x70 hyperplane matrix M(w,u) of the g-side hyperplane u.g = 0 (own construction).

For a 4-subset r of the eight forms, the row is the quartic form in f
    det[ u ; A_r(w,f) ]  (5x5: first row u, then the rows of the 8x5 matrix A(w,f), A[k][j] = sum_i f_i C_k[i][j](w)),
expanded in the 70 quartic monomials of f.  If (f,g) is a central pair with u.g = 0 and g != 0, then A(w,f) g = 0,
so every such 5x5 determinant vanishes at f: M(w,u) v4(f) = 0, v4(f) = quartic monomial vector.
Output: M[c][e] (c = 0..4 for u_c, e = 0..4 for w^e) as 70x70 integer matrices, JSON.
"""
import json, itertools, sys
import flint
from forms import central_forms_int

C = central_forms_int()
names = ('f1', 'f2', 'f3', 'f4', 'f5', 'w')
ctx = flint.fmpz_mpoly_ctx.get(names, 'lex')
F = ctx.gens()[:5]
W = ctx.gens()[5]

A = [[sum((F[i] * sum((C[k][i][j][e] * W**e for e in range(len(C[k][i][j]))), ctx.from_dict({}))
           for i in range(5)), ctx.from_dict({})) for j in range(5)] for k in range(8)]


def det(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    s = ctx.from_dict({})
    for c in range(n):
        if m[0][c] == 0:
            continue
        sub = [row[:c] + row[c + 1:] for row in m[1:]]
        term = m[0][c] * det(sub)
        s = s + term if c % 2 == 0 else s - term
    return s


monos = [e for e in itertools.product(range(5), repeat=5) if sum(e) == 4]
monos.sort(reverse=True)  # f1^4 first
assert len(monos) == 70
midx = {m: i for i, m in enumerate(monos)}
rows = list(itertools.combinations(range(8), 4))
assert len(rows) == 70

M = [[[[0] * 70 for _ in range(70)] for _ in range(5)] for _ in range(5)]
maxe = 0
for ri, r in enumerate(rows):
    Ar = [A[k] for k in r]
    for c in range(5):
        sub = [row[:c] + row[c + 1:] for row in Ar]
        mn = det(sub)
        sign = 1 if c % 2 == 0 else -1
        for exps, coef in mn.terms():
            fm = tuple(exps[:5])
            e = exps[5]
            maxe = max(maxe, e)
            M[c][e][ri][midx[fm]] += sign * int(coef)
print('max w-exponent in an entry:', maxe)
# w-degree of each row
rowdeg = []
for ri in range(70):
    d = max([e for c in range(5) for e in range(5) if any(M[c][e][ri])], default=-1)
    rowdeg.append(d)
print('row w-degrees: sum =', sum(rowdeg), 'counts', {d: rowdeg.count(d) for d in set(rowdeg)})
json.dump({'monos': monos, 'rows': rows, 'M': M}, open(sys.argv[1], 'w'))
print('written', sys.argv[1])
