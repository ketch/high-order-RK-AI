"""Convert a method file (a/c/d/b lines) to the raw layout of the search drivers (header line, then one line:
A strictly lower row by row, c, d, b), keeping the printed digits.  Usage: python3 to_raw.py method.txt out.txt"""
import sys
A, c, d, b = {}, {}, {}, {}
for line in open(sys.argv[1]):
    if line.startswith('#') or not line.strip():
        continue
    f = line.split()
    if f[0] == 'a':
        A[(int(f[1]), int(f[2]))] = f[3]
    else:
        {'c': c, 'd': d, 'b': b}[f[0]][int(f[1])] = f[2]
s = len(c)
def val(v):
    if '/' in v:
        from mpmath import mp, mpf
        mp.dps = 80
        n, m = v.split('/')
        return mp.nstr(mpf(int(n)) / int(m), 75)
    return v
vals = [val(A.get((i, j), '0')) for i in range(1, s + 1) for j in range(1, i)]
vals += [val(c[i]) for i in range(1, s + 1)] + [val(d[i]) for i in range(1, s + 1)] + [val(b[i]) for i in range(1, s + 1)]
with open(sys.argv[2], 'w') as f:
    f.write(f'# raw layout of {sys.argv[1]}\n' + ' '.join(vals) + '\n')
