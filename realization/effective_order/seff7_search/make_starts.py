"""Start vectors for eo7.jl (start=file:...) from stored method files (a/b layout).
Usage: python3 make_starts.py out.txt s how file1 [file2 ...]
  how = same : method has s stages; line = A strict lower row by row, b
        drop : method has s+1 stages; drop the last stage, rescale b_1..b_s to sum 1
        add  : method has s-1 stages; append a stage with c_s = 1 split evenly over the previous columns, b_s = 0
        z    : method has s stages; write the full eo7/eobj parameter vector (A, b, beta on btrees for p = s)
               one number per line (for tests; only the first file is used; needs p given as env P)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
out, s, how = sys.argv[1], int(sys.argv[2]), sys.argv[3]
lines = []
for fn in sys.argv[4:]:
    ss, Ad, bd, betad = eob.read_method(fn)
    A = {k: float(v) for k, v in Ad.items()}
    b = {k: float(v) for k, v in bd.items()}
    if how == 'same':
        assert ss == s
    elif how == 'drop':
        assert ss == s + 1
        tot = sum(b[i] for i in range(1, s + 1))
        b = {i: b[i] / tot for i in range(1, s + 1)}
    elif how == 'add':
        assert ss == s - 1
        for j in range(1, s):
            A[(s, j)] = 1.0 / (s - 1)
        b[s] = 0.0
    elif how == 'z':
        assert ss == s
        p = int(os.environ['P'])
        S = eob.System(s, p)
        z = [Ad.get((i, j), '0') for i in range(2, s + 1) for j in range(1, i)] + [bd[i] for i in range(1, s + 1)]
        z += [betad.get(t, '0') for t in S.btrees]
        open(out, 'w').write('\n'.join(z) + '\n')
        sys.exit(0)
    v = [A.get((i, j), 0.0) for i in range(2, s + 1) for j in range(1, i)] + [b[i] for i in range(1, s + 1)]
    lines.append(' '.join(repr(x) for x in v))
open(out, 'w').write('# starts from ' + ' '.join(os.path.basename(f) for f in sys.argv[4:]) + ' how=' + how + '\n'
                     + '\n'.join(lines) + '\n')
print(len(lines), 'starts written to', out)
