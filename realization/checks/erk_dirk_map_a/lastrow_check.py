"""Check A: Lemma R at stage s-1 of the explicit (12,19) method [N]. The note reports that the row of stage s-1
(orthogonal to F_10) acts as I^2_1 although c_(s-1) != 1, which Lemma R would forbid if its hypothesis held. Here:
dimension of the rows ending before stage s-1 (stages 2..s-2) orthogonal to F_9."""
import sys
from pathlib import Path
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rows_check as R
mp.mp.dps = 60
fn = sys.argv[1]
A, b = R.load(fn)
s = A.rows
c = [sum(A[i, j] for j in range(s)) for i in range(s)]
res = R.residual_cols(A, c, [mp.mpf(1)] * s, 10)
for k, m in ((10, s - 1), (9, s - 2)):
    F = [v for L in range(k + 1) for v in res[L]]
    null, sv = R.nullrows(F, list(range(1, m)), s)
    print("rows on stages 2..%d orthogonal to F_%d: dimension %d" % (m, k, len(null)))
print("c_(s-1) =", mp.nstr(c[s - 2], 10))
