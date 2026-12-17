"""At the tableaux over F_31: (H) (o in T_6(13), o' in T'_6(13)), a = 0 (o in T_6(14) or o' in T'_6(14)), the six products
B(h, o') for h in <Jo, tJo, J^2 o, o, to, t^2 o>, and whether v0' is proportional to v0.  usage: python3 check_six.py FILE.npz ..."""
import sys, numpy as np
from endspaces import T, Tright, rref, Bform, inv
for fn in sys.argv[1:]:
    d = np.load(fn); q = int(d['q']); A = [[int(x) % q for x in r] for r in d['A']]; b = [int(x) % q for x in d['b']]; c = [int(x) % q for x in d['c']]
    pad = lambda p_, n=9: (list(p_) + [0] * n)[:n]
    Jp = lambda p_: [0] + [p_[j] * inv(j + 1, q) % q for j in range(len(p_))]
    tp = lambda p_: [0] + list(p_)
    insp = lambda f, S: len(rref([pad(x) for x in S] + [pad(f)], q)[0]) == len(rref([pad(x) for x in S], q)[0]) if S else not any(f)
    v0 = T(A, c, 5, 11, q)[0][1]; v0r = Tright(A, c, b, 5, 11, q)[0][1]; o = Jp(v0); orr = Jp(v0r)
    H = (insp(o, [p_ for x, p_ in T(A, c, 6, 13, q)]), insp(orr, [p_ for x, p_ in Tright(A, c, b, 6, 13, q)]))
    a0 = (insp(o, [p_ for x, p_ in T(A, c, 6, 14, q)]), insp(orr, [p_ for x, p_ in Tright(A, c, b, 6, 14, q)]))
    six = [Bform(pad(h), pad(orr), q) for h in (Jp(o), tp(Jp(o)), Jp(Jp(o)), o, tp(o), tp(tp(o)))]
    prop = len(rref([pad(v0), pad(v0r)], q)[0]) == 1
    print(fn.split('/')[-1], '(H):', H, 'o in T_6(14), o\' in T\'_6(14):', a0, 'six products:', six, "v0' ~ v0:", prop)
