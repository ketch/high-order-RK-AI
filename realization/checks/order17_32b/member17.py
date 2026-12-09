"""member17.py SYSTEM D deg drop [coord]   [M]: is the target in the row space modulo 2147483587?  Compares the rank with and without the row of the target (no null space needed)."""
import sys, numpy as np, exact17 as E
X, D, deg, drop = sys.argv[1], int(sys.argv[2]), tuple(map(int, sys.argv[3].split(','))), int(sys.argv[4]); sizes, names, gens = E.system(X, D, (sys.argv+['S'])[5], drop); tm = [0]*len(names)
for v, e in (('n1', deg[0]), ('w1', deg[1]-1), ('b' if X == 'Y1' else 'f', 1), ('w2', deg[2]), ('w3', deg[3])): tm[names.index(v)] += e
cols, index, ptr, col, val, _ = E.matrix(sizes, gens, deg, E.order('-3-1-0+2', sizes)); o = np.argsort(-col[ptr[:-1]], kind='stable'); ptr, col, val = E.sub(ptr, col, val, o); n = len(cols); p = 2147483587
R0 = E.elim(ptr, col, val, n, p)[0]; R1 = E.elim(np.append(ptr, ptr[-1]+1), np.append(col, np.int32(index[tuple(tm)])), np.append(val, np.int64(1)), n, p)[0]
print(X, 'D =', D, deg, 'drop', drop, ': rank', R0, ', with the row of the target', R1, ':', 'in' if R0 == R1 else 'NOT in', 'the row space')
