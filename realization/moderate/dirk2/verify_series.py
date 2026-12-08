"""Independent test from a tableau file only (imports nothing from this project).  One step of size h for y' = f(y) in dimension 3,
f_i = q_i(y)/(1 + l_i(y)) (q_i quadratic, l_i linear, random rational coefficients, y(0) = 0), as power series in h in exact rational or multiple
precision arithmetic; compares with the series of the exact solution.  usage: python3 verify_series.py FILE ORDER DIGITS"""
import sys
from mpmath import mp, mpf
import random
def read(fn):
    a, b = {}, {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        if t[0] == 'a': i, j = int(t[1]), int(t[2]); assert 1 <= j <= i; a[i-1, j-1] = mpf(t[3])
        elif t[0] == 'b': b[int(t[1])-1] = mpf(t[2])
        else: raise ValueError(line)
    s = 1+max(max(i for i, _ in a), max(b)); return s, a, [b.get(i, mpf(0)) for i in range(s)]
class Field:
    """series coefficients of f(Y(h)) at one point: feed coefficient m of Y, get coefficient m of f"""
    def __init__(self, data): self.q0, self.q1, self.q2, self.l = data; self.Y = [[], [], []]; self.F = [[], [], []]
    def feed(self, y):
        m = len(self.Y[0]); Y, F = self.Y, self.F
        for i in range(3): Y[i].append(y[i])
        pr = {(j, k): sum(Y[j][r]*Y[k][m-r] for r in range(m+1)) for j in range(3) for k in range(j, 3)}; out = []
        for i in range(3):
            num = (self.q0[i] if m == 0 else 0)+sum(self.q1[i][j]*y[j] for j in range(3))+sum(self.q2[i][jk]*v for jk, v in pr.items())
            L = [sum(self.l[i][j]*Y[j][r] for j in range(3)) for r in range(m+1)]          # (1+L) F = num, L[0] = 0
            out.append(num-sum(L[r]*F[i][m-r] for r in range(1, m+1)))
        for i in range(3): F[i].append(out[i])
        return out
def run(fn, p, seed, change=None):
    s, a, b = read(fn); rnd = random.Random(seed); R = lambda: mpf(rnd.randint(-12, 12))/8
    if change: i, j, e = change; a[i, j] = a.get((i, j), mpf(0))+e; a[i, 0] = a.get((i, 0), mpf(0))-e
    data = ([R()+2 for _ in range(3)], [[R() for _ in range(3)] for _ in range(3)], [{(j, k): R() for j in range(3) for k in range(j, 3)} for _ in range(3)], [[R() for _ in range(3)] for _ in range(3)])
    E = Field(data); y = [mpf(0)]*3; st = [Field(data) for _ in range(s)]; Y = [[mpf(0)]*3 for _ in range(s)]; out = []
    for m in range(p+2):
        k = E.feed(y); y = [v/(m+1) for v in k]; K = [st[i].feed(Y[i]) for i in range(s)]; num = [sum(b[i]*K[i][d] for i in range(s)) for d in range(3)]
        out.append(max(abs(u-v) for u, v in zip(num, y))/max(abs(v) for v in y)); Y = [[sum(a[i, j]*K[j][d] for j in range(i+1) if (i, j) in a) for d in range(3)] for i in range(s)]
    return s, out
if __name__ == '__main__':
    fn, p = sys.argv[1], int(sys.argv[2]); mp.dps = int(sys.argv[3])
    for seed in (11, 12, 13):
        s, e = run(fn, p, seed); print('stages', s, 'system', seed, 'orders 1..%d: largest relative defect' % p, mp.nstr(max(e[:p]), 3), '| orders %d, %d:' % (p+1, p+2), [mp.nstr(v, 3) for v in e[p:]]); assert max(e[:p]) < mpf(10)**-25 < e[p]
    s, e = run(fn, p, 11, (s//2, s//3, mpf(10)**-9)); print('control, one entry changed by 1e-9:', [mp.nstr(v, 1) for v in e[:p]])
