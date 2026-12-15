"""Control: round every number of a factored archive (forward.moves, adjoint.moves) to N significant digits.
Usage: python3 truncate_moves.py IN.zip OUT.zip N"""
import json
import sys
import zipfile
from decimal import Decimal, getcontext

N = int(sys.argv[3])
getcontext().prec = N


def rnd(t):
    if "/" in t:           # rational node, kept exact
        return t
    return str(+Decimal(t))


def walk(x):
    if isinstance(x, str):
        return rnd(x)
    if isinstance(x, list):
        return [walk(y) for y in x]
    return x


with zipfile.ZipFile(sys.argv[1]) as zi, zipfile.ZipFile(sys.argv[2], "w", zipfile.ZIP_DEFLATED) as zo:
    for name in ("forward.moves", "adjoint.moves"):
        out = []
        for line in zi.read(name).decode().splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            if len(rec) == 4:        # node (exact), f(1), g, m
                rec = [rec[0], rnd(rec[1]), [[j, rnd(w)] for j, w in rec[2]], [[j, rnd(w)] for j, w in rec[3]]]
            else:                    # dense-output selection (ints) and inverse
                rec = [rec[0], walk(rec[1])]
            out.append(json.dumps(rec))
        zo.writestr(name, "\n".join(out) + "\n")
print("rounded to", N, "significant digits:", sys.argv[2])
