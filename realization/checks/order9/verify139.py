"""Stand-alone check of tableau_F139sq.txt with integer arithmetic only: c = A1 and b w 1 = w^1 integrated over [0,1], for all words of length <= 8 (A1 = C1 not assumed).
Run: python3 verify139.py"""
from itertools import product
P = 139
mul = lambda x, y: ((x[0]*y[0] - 5*x[1]*y[1]) % P, (x[0]*y[1] + x[1]*y[0]) % P)
add = lambda x, y: ((x[0] + y[0]) % P, (x[1] + y[1]) % P)
A = [[(0, 0)]*12 for _ in range(12)]; b = [(0, 0)]*12
for l in open('tableau_F139sq.txt'):
    w = l.split()
    if w[0] == 'a': assert int(w[2]) < int(w[1]); A[int(w[1])-1][int(w[2])-1] = (int(w[3]), int(w[4]))
    elif w[0] == 'b': b[int(w[1])-1] = (int(w[2]), int(w[3]))
def S(it):
    s = (0, 0)
    for x in it: s = add(s, x)
    return s
c = [S(r) for r in A]; bad = [0]*10; n = 0
assert all((x*x + 5) % P for x in range(P))                              # r^2 = -5 is irreducible
for L in range(10):
    for w in product('AC', repeat=L):                                    # w[0] acts first
        v = [(1, 0)]*12; k, q = 0, 1
        for ch in w:
            if ch == 'A': v = [S(mul(A[i][j], v[j]) for j in range(i)) for i in range(12)]; q = q*pow(k + 1, -1, P) % P
            else: v = [mul(x, y) for x, y in zip(c, v)]
            k += 1
        n += 1; bad[L] += S(mul(x, y) for x, y in zip(b, v)) != (q*pow(L + 1, -1, P) % P, 0)
print('words', n, '; failures by length 0..9:', bad); assert not any(bad[:9]) and bad[9]
# is it a full order-9 method?  first non-caterpillar condition: the tree [ [t^1... ] : b (Ac)^2 = 1/20
Ac = [S(mul(A[i][j], c[j]) for j in range(i)) for i in range(12)]
print('b.(Ac*Ac) =', S(mul(x, mul(y, y)) for x, y in zip(b, Ac)), ' exact 1/20 =', pow(20, -1, P))
