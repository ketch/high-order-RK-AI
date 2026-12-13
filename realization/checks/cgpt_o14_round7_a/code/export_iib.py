"""Export the IIb ordinary first-pivot equations used by round6/iib/lift.py (input.py) to JSON strings.
Run with the round-six environment (see run_export.sh). Read-only with respect to the sources."""
import json, sys
from input import E, co, n, opening, inverse_pairing
I = inverse_pairing()
out = dict(
    E=[str(v) for v in E],              # cubic in D: coefficients (ascending powers of D), polys in a=k, b=X
    co=[[str(v) for v in row] for row in co],   # cofactors t, s, beta, u: lists of coefficients in D
    n=[str(v) for v in n],              # primitive moments n_1..n_6
    opening=str(opening),
    I=[[str(I[i, j]) for j in range(6)] for i in range(6)],
)
json.dump(out, sys.stdout)
