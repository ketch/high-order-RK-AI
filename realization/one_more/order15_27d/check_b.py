"""Exception (b) of [O2] Prop. 2 at the tableaux over F_31: is the unit column e_27 in E_8 (columns w 1, |w| <= 8), and is the
unit row e_1 in hat-E_8 (rows b w, |w| <= 8)?  Also: the polynomial attached to e_27 / e_1 in that case.  usage: python3 check_b.py FILE.npz ..."""
import sys, numpy as np
from endspaces import words, colpoly, rowpoly, rref
for fn in sys.argv[1:]:
    d = np.load(fn); q = int(d['q']); A = [[int(x) % q for x in r] for r in d['A']]; b = [int(x) % q for x in d['b']]; c = [int(x) % q for x in d['c']]; n = len(c)
    out = []
    for kind in ('col', 'row'):
        vecs = []
        for w in words(8):
            x, pol = colpoly(A, c, w, q, 8) if kind == 'col' else rowpoly(A, c, b, w, q, 8)
            vecs.append(list(x) + pol)
        R, piv = rref(vecs, q)
        e = [0] * n; e[n - 1 if kind == 'col' else 0] = 1
        Rn, _ = rref([r[:n] for r in vecs], q); Re, _ = rref([r[:n] for r in vecs] + [e], q)
        inside = len(Rn) == len(Re)
        out.append('%s: dim %d, unit %s in span: %s' % (kind, len(Rn), 'e_27' if kind == 'col' else 'e_1', inside))
    print(fn.split('/')[-1], ' | '.join(out))
