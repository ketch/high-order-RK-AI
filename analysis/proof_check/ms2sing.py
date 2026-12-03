"""Convert an msolve input file to a Singular script computing an exact std over QQ (proof checker).
Singular's std() over characteristic 0 uses exact rational arithmetic (not the probabilistic modStd)."""
import sys
src, dst = sys.argv[1], sys.argv[2]
lines = open(src).read().strip().split('\n')
names, ch = lines[0], lines[1]
assert ch.strip() == '0'
body = ''.join(lines[2:])
with open(dst, 'w') as f:
    f.write(f'ring R = 0,({names}),dp;\noption(redSB);\nideal I = {body};\n')
    f.write('int t0 = timer;\nideal G = std(I);\n')
    f.write('if (size(G) == 1 && G[1] == 1) { "RESULT: UNIT IDEAL (empty over the algebraic closure of QQ)"; }\n')
    f.write('else { "RESULT: NOT UNIT, size", size(G), "dim", dim(G); }\n')
    f.write('"cpu seconds", timer - t0;\nquit;\n')
