"""Numbers in the text of the preprint and in realization/nonlinear/COMPARISON.md"""
import math
from repeated_nodes import repeated_nodes
d = lambda p: (p-1)//2
L1 = lambda p: 2/(3*math.sqrt(8))*d(p)**1.5-1.25*d(p)            # Theorem 1.1
L2 = lambda p: 2/3*(p//2)**1.5-1.5*p                              # proof of the theorem with sqrt2/6
u = [5]
while u[-1] < 10**5: n = len(u)-1; u.append((4*u[-1]+2*n+3)//3)
B75 = lambda p: max(p+n+1 for n, v in enumerate(u) if p >= v)
def above(f, g, P=6000, strict=True):
    ok = [p for p in range(10, P) if math.ceil(f(p)-1e-9) > g(p)]; last = max(p for p in range(10, P) if p not in set(ok)); return last+1, [p for p in ok if p < last]
print("Theorem 1.1 above p+3 for all p >=, and before:", above(L1, lambda p: p+3))
print("Theorem 1.1 above Butcher 1975:", above(L1, B75))
print("sharper bound above p+3:", above(L2, lambda p: p+3)); print("sharper bound above Butcher 1975:", above(L2, B75))
print("sharper bound > Theorem 1.1 for all p >=:", max(p for p in range(10, 6000) if L2(p) <= L1(p))+1)
assert all(p**3 <= 576*math.ceil(L1(p))**2 for p in range(256, 20000))
# exact sum instead of the closed form: g_j = least integer with m_j+1 <= (2g+3)(2u+3), u <= g
def g(m):
    k = 0
    while m+1 > (2*k+3)**2: k += 1
    return k
S2 = lambda p: sum(g(min(j, p-1-j)) for j in range(p))
# ours, q = floor(p/2)
dm = lambda j: next(x for x in range(10**4) if j+1 <= x*x+3*x+1)
def grow(s, K):
    s = list(s)
    while len(s) <= K: k = len(s); s.append(max(s[k-1]+2, s[k-2]+dm(k-2)))
    return s[K]
COL, ROW, ROW0 = (0, 0, 1, 2, 3, 5), (0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 5, 6)      # quoted: short_proofs.tex
def ours(p):
    q = p//2; E = q+1+grow(COL, q)
    return E+min(grow(s, q-1) for s in (COL, ROW, ROW0)) if p % 2 == 0 else E+min(1+grow(COL, q), 1+grow(ROW, q), grow(ROW0, q))
closed = lambda p: 2/3*(p//2-3)**1.5-(p//2)/2
print("p, preprint closed form (rounded up), preprint with the integer recursion, our closed form (rounded up), our recursion")
for p in (12, 13, 14, 15, 16, 20, 40, 100, 200, 400, 1000, 10000): print(p, math.ceil(L2(p)), S2(p), math.ceil(closed(p)), ours(p))
print("closed forms: ours larger for all 12 <= p <= 20000:", all(closed(p) > L2(p) for p in range(12, 20001)))
# finite upper bound: proved charge against p^2/4; examples with repeated nodes
assert min(p for p in range(2, 700000) if 201*p**1.5 < p*p/4) == 646417
repeated_nodes()
