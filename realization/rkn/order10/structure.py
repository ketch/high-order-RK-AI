"""Print the simplifying-assumption defects of a stored RKN method (layout of ../methods: a/c/d/b lines).
Column defects (stage i):  A c^k - c^{k+2}/((k+1)(k+2)),  k = 0..5   (A1 = c^2/2 is k = 0)
Row defects (stage j):     d C^k A - d p_k(C),  p_k(t) = ((1-t) - (1-t^{k+2})/(k+2))/(k+1),  k = 0..3
                           (k = 0: dA = d(1-c)^2/2)
Weight relation:           b - d(1-c)   (bbar = b(1-c) in HNW's notation)
Entries below 1e-30 are printed as 0.  Usage: python3 structure.py method.txt [dps]
"""
import sys
import mpmath as mp

fn = sys.argv[1]
mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 60
A, c, d, b = {}, {}, {}, {}
for line in open(fn):
    if line.startswith('#') or not line.strip():
        continue
    f = line.split()
    v = mp.mpf(f[-1]) if '/' not in f[-1] else mp.mpf(int(f[-1].split('/')[0])) / int(f[-1].split('/')[1])
    if f[0] == 'a':
        A[(int(f[1]) - 1, int(f[2]) - 1)] = v
    else:
        {'c': c, 'd': d, 'b': b}[f[0]][int(f[1]) - 1] = v
s = len(c)
Am = [[A.get((i, j), mp.mpf(0)) for j in range(s)] for i in range(s)]
cv = [c[i] for i in range(s)]; dv = [d[i] for i in range(s)]; bv = [b[i] for i in range(s)]


def fmt(x):
    return '0' if abs(x) < mp.mpf(10) ** -30 else mp.nstr(x, 3)


print('c   :', ' '.join(mp.nstr(x, 8) for x in cv))
print('d   :', ' '.join(fmt(x) for x in dv))
print('b-d(1-c):', ' '.join(fmt(bv[i] - dv[i] * (1 - cv[i])) for i in range(s)))
for k in range(6):
    col = [mp.fsum(Am[i][j] * cv[j] ** k for j in range(s)) - cv[i] ** (k + 2) / ((k + 1) * (k + 2)) for i in range(s)]
    print(f'col k={k}:', ' '.join(fmt(x) for x in col))
for k in range(4):
    pk = lambda t: ((1 - t) - (1 - t ** (k + 2)) / (k + 2)) / (k + 1)
    row = [mp.fsum(dv[i] * cv[i] ** k * Am[i][j] for i in range(s)) - dv[j] * pk(cv[j]) for j in range(s)]
    print(f'row k={k}:', ' '.join(fmt(x) for x in row))
print('max |entry|:', mp.nstr(max(abs(x) for x in list(A.values()) + cv + dv + bv), 4))
