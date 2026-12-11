"""ms2sing.py FILE.ms OUT.sing [CHAR] [slim] : Singular script computing a standard basis (std, or
slimgb with 'slim') of the system in an msolve input file over Q (CHAR 0, exact rational arithmetic,
default) or modulo CHAR; prints the time and whether 1 is in the ideal."""
import sys
lines = open(sys.argv[1]).read().splitlines()
V, eqs = lines[0], ' '.join(lines[2:])
ch = sys.argv[3] if len(sys.argv) > 3 else '0'
alg = 'slimgb' if len(sys.argv) > 4 and sys.argv[4] == 'slim' else 'std'
s = 'ring r=%s,(%s),dp;\noption(redSB);\nideal I=%s;\n' % (ch, V, eqs)
s += 'int t0=rtimer; ideal G=%s(I); "seconds", rtimer-t0; "size", size(G); "unit ideal:", (size(G)==1 && G[1]==1);\nquit;\n' % alg
open(sys.argv[2], 'w').write(s)
