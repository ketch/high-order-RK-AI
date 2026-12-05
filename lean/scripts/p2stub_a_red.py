"""Check of Red.lean's statements (red_nodes, red_wvec for all i, red_dot) on duplicated-stage
tableaux, exact rationals. Stub agent S-a, 2026-12-05."""
from fractions import Fraction as F
import random, itertools
random.seed(3)
fails = 0
def nodes(a, N): return [sum(a[i][j] for j in range(i)) for i in range(N)]
def mulA(a, v, N): return [sum(a[i][j]*v[j] for j in range(i)) for i in range(N)]
def wvec(a, w, N):
    c = nodes(a, N); v = c[:]
    for Z in reversed(w):
        v = mulA(a, v, N) if Z == 'A' else [c[i]*v[i] for i in range(N)]
    return v
words = [w for L in range(5) for w in itertools.product('AC', repeat=L)]
for trial in range(12):
    s = random.randint(4, 7); N = s + 3   # global size beyond s
    l = random.randint(1, s-2); M = random.randint(l+1, s-1)
    a = [[F(random.randint(-3, 3)) for j in range(N)] for i in range(N)]
    for j in range(N):
        a[M][j] = a[l][j] if j < l else F(0)
    b = [F(random.randint(-3, 3)) for _ in range(N)]
    kap = [F(0)]*N; kap[l] = F(1)
    sig = lambda i: i if i < M else i+1
    def redA(i, j):
        return a[sig(i)][sig(j)] + (a[sig(i)][M]*kap[j] if (M < sig(i) and 1 <= j < M) else 0)
    Nr = N - 1
    c = nodes(a, N)
    ar = [[(c[sig(i)] - sum(redA(i, jj) for jj in range(1, i))) if j == 0 else redA(i, j) for j in range(Nr)] for i in range(Nr)]
    br = [b[sig(j)] + (b[M]*kap[j] if 1 <= j < M else 0) for j in range(Nr)]
    cr = nodes(ar, Nr)
    for i in range(Nr):
        if cr[i] != c[sig(i)]: fails += 1
    for w in words:
        assert wvec(a, w, N)[M] == wvec(a, w, N)[l]
        vr = wvec(ar, w, Nr); v = wvec(a, w, N)
        for i in range(Nr - 1):   # all i whose sig(i) < N
            if vr[i] != v[sig(i)]: fails += 1
        if sum(br[i]*vr[i] for i in range(s-1)) != sum(b[i]*v[i] for i in range(s)): fails += 1
print("FAILURES:", fails)
