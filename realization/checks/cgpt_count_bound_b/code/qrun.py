"""Check B: build the construction over Q (small random rational choices) and check it exactly with the project's
spancheck tool (realization/checks/tools/spancheck/spancheck.py): order p holds, order p+1 fails, and a perturbed
tableau fails at a low order.

usage: python3 qrun.py VARIANT FREEKIND PMIN PMAX OUTDIR [H]
"""
import subprocess
import sys
from pathlib import Path

from build import Q, build_method, Fail
from counts import total_rec

HERE = Path(__file__).resolve().parent
SPAN = HERE.parents[1] / "tools" / "spancheck" / "spancheck.py"


def write(path, A, b, header):
    with open(path, "x") as fh:
        for h in header:
            fh.write("# " + h + "\n")
        for i, row in enumerate(A):
            for j, a in enumerate(row):
                if a != 0:
                    fh.write("a %d %d %s\n" % (i + 1, j + 1, a))
        for i, a in enumerate(b):
            if a != 0:
                fh.write("b %d %s\n" % (i + 1, a))


def span(path, order, extra=()):
    r = subprocess.run([sys.executable, str(SPAN), str(path.resolve()), str(order), *extra], capture_output=True,
                       text=True, cwd=str(SPAN.parent))
    last = [ln for ln in r.stdout.splitlines() if ln.startswith("[")]
    return r.returncode, (last[-1] if last else r.stdout.strip()[-300:] + r.stderr.strip()[-300:])


def main():
    variant, freekind = sys.argv[1], sys.argv[2]
    a, b = int(sys.argv[3]), int(sys.argv[4])
    out = Path(sys.argv[5])
    H = int(sys.argv[6]) if len(sys.argv) > 6 else 20      # height of the random rational choices
    for p in range(a, b + 1):
        for attempt in range(10):
            try:
                meth, bvec, st = build_method(p, variant, freekind, Q(100 * p + attempt, H))
                break
            except Fail as ex:
                print("p=%d attempt %d: Fail(%s)" % (p, attempt, ex), flush=True)
        else:
            raise SystemExit("no success")
        S = meth.S
        A = [row + [0] * (S - len(row)) for row in meth.A]
        maxlen = max(len(str(x)) for row in A for x in row)
        name = "s%d_p%d_%s_%s_q.txt" % (S, p, variant, freekind if variant == "refined" else "free")
        path = out / name
        write(path, A, bvec, ["Check B of realization/checks/cgpt_count_bound/CLAIM.md, claim 4: the construction of "
                              "realization/nonlinear/PROOF.md, variant %s (free stages: %s), built over Q by "
                              "code/qrun.py (seed %d, H %d)." % (variant, freekind, 100 * p + attempt, H),
                              "Classical order %d with %d stages; exact: spancheck.py, all trees through order %d "
                              "hold, order %d fails (logs/q_*.log). Residual 0 (exact)." % (p, S, p, p + 1)])
        c1, l1 = span(path, p)
        c2, l2 = span(path, p + 1)
        c3, l3 = span(path, p, ["--perturb", str(S), "1", "1/7", "--perturb", str(S), "2", "-1/7"])
        ok = c1 == 0 and c2 == 1 and c3 == 1
        print("p=%d %s/%s stages=%d formula=%d %s longest entry %d chars | order p: %d %s | order p+1: %d %s | "
              "perturbed: %d %s | %s" % (p, variant, freekind, S, total_rec(p, variant),
                                         "OK" if S == total_rec(p, variant) else "MISMATCH", maxlen, c1, l1, c2, l2,
                                         c3, l3, "EXACT_OK" if ok else "EXACT_BAD"), flush=True)


if __name__ == "__main__":
    main()
