"""dump_first.py FIRST.json SEEDFILE OUT: builds the first part with the author's builder (fbuild.build_first, read-only
import from ~/rk_recipes/w) and writes the tableau A, the nodes c, the marks (node, stage) and the author's dense-output
rows B_d, d = 0..K, at 110 digits, for checker B's own tree test (tree_first_b.jl). Nothing else of the author's is used."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.expanduser('~/rk_recipes/w'))
import json
import mpmath as mp
from fbuild import build_first, coefrows
mp.mp.dps = 110
D = json.load(open(sys.argv[1])); S, marks = build_first(D, sys.argv[2], False, 0); K = D['K']; B = coefrows(S, K)
with open(sys.argv[3], 'x') as f:
    f.write("# first part built by fbuild.build_first from %s and %s; K = %d, stages %d\n" % (sys.argv[1], sys.argv[2], K, S.n))
    f.write("K %d\n" % K)
    for i in range(S.n):
        for j in range(len(S.A[i])):
            if j >= i: assert S.A[i][j] == 0, ("not explicit", i, j); continue
            if S.A[i][j] != 0: f.write("a %d %d %s\n" % (i + 1, j + 1, mp.nstr(S.A[i][j], 110)))
    for i in range(S.n): f.write("c %d %s\n" % (i + 1, mp.nstr(S.c[i], 110)))
    for x, s in marks: f.write("m %d %s\n" % (s + 1, mp.nstr(x, 110)))
    for d in range(K + 1):
        for j in range(S.n):
            if j < len(B[d]) and B[d][j] != 0: f.write("B %d %d %s\n" % (d, j + 1, mp.nstr(B[d][j], 110)))
print("written", sys.argv[3], "stages", S.n, "marks", [(mp.nstr(x, 8), s + 1) for x, s in marks])
