"""Extra structural checks: simplifying assumptions, equal-node digits, weights of 1250."""
import os, sys
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rknchk as R
mp.mp.dps = 150
MD = os.path.abspath(os.path.join(HERE, '..', '..', 'rkn', 'order10', 'methods'))
e = lambda x: mp.nstr(x, 3)
Ms = {}
for fn in sorted(os.listdir(MD)):
    if not (fn.startswith('s10_p10') or fn.startswith('s9_p9')):
        continue
    M = R.read_method(os.path.join(MD, fn)); Ms[fn] = M
    s, A, c, d, b = M['s'], M['A'], M['c'], M['d'], M['b']
    Ac = [mp.fsum(A[i][j] * c[j] for j in range(s)) for i in range(s)]
    Ac2 = [mp.fsum(A[i][j] * c[j] ** 2 for j in range(s)) for i in range(s)]
    dA = [mp.fsum(d[i] * A[i][j] for i in range(s)) for j in range(s)]
    r1 = max(abs(Ac[i] - c[i] ** 3 / 6) for i in range(2, s))
    r2 = max(abs(Ac2[i] - c[i] ** 4 / 12) for i in range(2, s))
    r3 = max(abs(dA[j] - d[j] * (1 - c[j]) ** 2 / 2) for j in range(s))
    imax = max(((abs(A[i][j]), i + 1, j + 1) for i in range(s) for j in range(s)))
    print(f'{fn}: max|Ac-c^3/6| (i>=3) {e(r1)}; max|Ac^2-c^4/12| (i>=3) {e(r2)}; max|dA-d(1-c)^2/2| {e(r3)}; '
          f'max|abar| {e(imax[0])} at ({imax[1]},{imax[2]})')
    eq = [(i + 1, j + 1, abs(c[i] - c[j])) for i in range(s) for j in range(i + 1, s) if abs(c[i] - c[j]) < 1e-20]
    if eq:
        print('   equal nodes: ' + ', '.join(f'c{i}=c{j} (|diff| {e(x)})' for i, j, x in eq))
M = Ms['s10_p10_H_1_1250.txt']
print('1250 d:', ', '.join(mp.nstr(x, 4) for x in M['d']))
print('1250 b:', ', '.join(mp.nstr(x, 4) for x in M['b']))
print('1250 abar column 9 (rows 10):', mp.nstr(M['A'][9][8], 6), '; column 2 nonzero rows:',
      [i + 1 for i in range(10) if abs(M['A'][i][1]) > 1e-40])
c1, c2 = Ms['s10_p10_H_1_1639.txt']['c'], Ms['s10_p10_H_1_2883.txt']['c']
print('1639 vs 2883 |c_i diff| i=2,3,4:', [e(abs(c1[i] - c2[i])) for i in (1, 2, 3)])
