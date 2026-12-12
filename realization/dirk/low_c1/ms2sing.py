"""Convert an msolve input file to a Singular script computing a Groebner basis over Q (exact; std, ordering dp).
usage: python3 ms2sing.py in.ms out.sing ; the script prints 'EMPTY' if the basis is {1}, else the basis size."""
import sys
L = open(sys.argv[1]).read().split('\n')
polys = '\n'.join(L[2:]).strip().rstrip(',')
with open(sys.argv[2], 'w') as f:
    f.write('ring r = 0, (%s), dp;\noption(redSB);\nideal I =\n%s;\nideal G = std(I);\n' % (L[0], polys))
    f.write('if (size(G) == 1 && G[1] == 1) { "EMPTY over Q"; } else { "basis size"; size(G); }\nquit;\n')
