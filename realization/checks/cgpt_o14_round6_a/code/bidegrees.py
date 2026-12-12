"""Own check of the bidegrees behind d_f = 1062 and d_z = 522 (round4.md, 'An explicit trace divisor'),
read from the integer export of round5/export.py (tables: C, U/common, V/common, tn, td, six moments).
Usage: python3 bidegrees.py EXPORT_FILE"""
import sys
names = ['C', 'Unum(c)', 'Vden(c)', 'tn', 'td'] + ['moment%d' % j for j in range(1, 7)]
with open(sys.argv[1]) as f:
    tok = f.read().split()
pos = 0; deg = {}
for name in names:
    n = int(tok[pos]); pos += 1
    I = J = 0
    for _ in range(n):
        i, j = int(tok[pos]), int(tok[pos+1]); pos += 4
        I, J = max(I, i), max(J, j)
    deg[name] = (I, J)
    print(name, 'bidegree (a, D) =', (I, J), 'terms', n)
mom = (max(deg['moment%d' % j][0] for j in range(1, 7)), max(deg['moment%d' % j][1] for j in range(1, 7)))
T = (max(deg['tn'][0], deg['td'][0]), max(deg['tn'][1], deg['td'][1]))
print('moments', mom, ' T', T)
da, dD, dc = 54, 90, 72  # pole degrees of a, D, c on the normalization (round4.md [Q])
df = mom[0]*da + mom[1]*dD + 5*dc
dz = T[0]*da + T[1]*dD + dc
print('d_f <=', df, ' d_z <=', dz, ' p0 <= 2 d_f + d_z =', 2*df + dz, ' 9 p0 =', 9*(2*df + dz))
