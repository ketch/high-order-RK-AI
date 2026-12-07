"""Tables of lower bounds (exact integer arithmetic).  Run: python3 bounds.py"""
from math import isqrt
def Delta(j):                      # least D with j+1 <= D^2+3D+1 (Theorem 9)
    D = 0
    while D*D + 3*D + 1 < j+1: D += 1
    return D
def dims(q, typ, superlin=True):  # lower bounds for dim F_k, 0 <= k <= q  (uniqueness of polynomials up to degree q is assumed where Theorem 9 is used)
    d = []
    for k in range(q+1):
        if typ == 'O': x = [0, 0, 0, 1, 2, 3, 5][k] if k <= 6 else d[k-1]+2
        else: x = [0, 0, 1, 2, 3, 4, 6][k] if k <= 6 else d[k-1]+2
        if superlin and k >= 2: x = max(x, d[k-2]+Delta(k-2))
        d.append(x)
    return d
def dirk(p, superlin=True):
    if p == 1: return 1
    q = p//2; O = dims(q, 'O', superlin); N = dims(q, 'N', superlin); N0 = N[:]
    if p == 2*q+1: return min(q+2+2*O[q], q+1+O[q]+N[q], q+1+2*N[q])
    if superlin and q >= 2: N0[q] = max(N[q-1]+1 if q < 7 else N[q-1]+2, dims(q, 'N', False)[q])   # no uniqueness in degree q for type N
    return min(q+1+O[q]+O[q-1], q+1+O[q]+N[q-1], q+N0[q]+N[q-1])
def count(p):                      # Theorem 10 (the count) only
    q = p//2
    if p <= 2: return 1
    if p == 2*q+1: return max(2, 3*q-2)
    return max(3, 3*q-4)
def inv(p): q = p//2; return q*(q+1)//2 if p == 2*q else q+1+2*(q*q//4)
if __name__ == '__main__':
    Zl = [1,1,2,3,4,5,7,8,10,11,13,15,18,19,21,22,24,25,27,29]; Zu = [1,1,2,3,4,5,7,8,10,12,14,15,18,21,24,27,30,34,38,42]
    Sl = [1,1,2,3,5,7,9,11,13,15,18,21,25,28,32,36,41,45,50,55]; Su = [1,1,2,3,5,7,9,11,13,17,20,23,26,30,34,38,43,48,54,59]
    print(' p  count  here  Zhang(char 0)  Zhang upper | nonzero diagonal: here  Zhang SDIRK lower, upper')
    for p in range(1, 41):
        q = p//2; x = dirk(p)
        if p >= 12: assert x == (5*q-15 if p % 2 == 0 else 5*q-12), (p, x)
        else: assert x == count(p) == Zl[p-1], (p, x)
        if p <= 20: assert Zl[p-1] <= x <= Zu[p-1] and inv(p) <= Sl[p-1] <= Su[p-1]
        print(f'{p:2d}  {count(p):4d}  {x:4d}', *( (f'{Zl[p-1]:10d} {Zu[p-1]:12d}       | {inv(p):10d} {Sl[p-1]:12d} {Su[p-1]:6d}',) if p <= 20 else (f'{"":23s}       | {inv(p):10d}',)))
    first = next(p for p in range(12, 200) if dirk(p) > dirk(p, False)); print('Theorem 9 first improves the bound at p =', first)
    for p in (60, 80, 100, 200, 500, 1000): print(p, 'linear', dirk(p, False), 'with Theorem 9', dirk(p), 'nonzero diagonal', inv(p))
