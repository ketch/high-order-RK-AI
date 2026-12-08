"""Test of two observations on all tableau files of the repository (tracked by git): python3 survey.py [PATTERN ...]

1. Trees and words: do the stage vectors of all rooted trees span the same spaces as those of the words in A and C? (f10)
2. Equal nodes: c_4 = c_5 if dim F_4 = 3, and the same at the other end (f08; first statement: Lemma "Opening" of short_proofs.tex, for p >= 8).
Uses check_structure.py. Files whose coefficients have too few digits for a clear gap are listed as skipped.
Output: survey.txt (appended; delete it to start again)."""
import re
import subprocess
import sys
import time

import check_structure as K
import common

OUT = common.HERE / "survey.txt"
tracked = subprocess.run(["git", "ls-files", "data", "search/solutions", "realization"], cwd=common.ROOT, capture_output=True, text=True, check=True).stdout.split()
files = []
for f in tracked:
    if not f.endswith(".txt") or not ("/methods/" in f or "solutions/" in f or f in common.FILES["explicit"].values()):
        continue
    n = f.split("/")[-1]
    m = re.match(r"s(\d+)_p(\d+)_", n) or re.match(r"(?:erk)(\d+)_(\d+)_", n) or re.match(r"s(\d+)_(\d+)_[a-z]\.txt", n) or re.match(r"order(\d+)_(\d+)", n)
    if not m:
        m2 = re.match(r"(?:cat_s|s)(\d+)_(?:linear_)?p(\d+)", n) or re.match(r"(?:lin|cat|model)(\d+)_s(\d+)", n) or re.match(r"(?:khashin|stepanov)(\d+)_order(\d+)", n)
        if not m2:
            continue
        m = m2
    a, b = int(m.group(1)), int(m.group(2))
    s, p = max(a, b), min(a, b)
    files.append((s, p, f))


if __name__ == "__main__":
    old = OUT.read_text() if OUT.exists() else ""
    start = time.time()
    for s, p, f in sorted(files):
        if f in old or (sys.argv[1:] and not any(x in f for x in sys.argv[1:])):
            continue
        if time.time() - start > 45:
            print("time limit, run again")
            break
        line = f"{f}: order {p}, {s} stages: "
        try:
            T = K.Tab(*K.load(common.ROOT / f, s), p)
            if abs(int(T.b.sum()) - K.ONE) > K.ONE >> 40:
                raise ValueError("sum of weights is not 1")
        except Exception as e:
            line += f"skipped, not read ({type(e).__name__}: {e})"
        else:
            for tol, gap in ((-28.0, 1e12), (-16.0, 1e10), (-11.0, 1e6)):
                K.MINGAP = gap
                try:
                    order, _ = T.own(tol=tol)
                    w, k = T.spaces(p - 1, tol=tol)
                    t, kt = T.spaces(p - 1, trees=True, tol=tol)
                    r, kr = T.spaces(min(5, p - 1), rows=True, tol=tol)
                    if k >= p // 2 and kt >= p // 2 and kr == min(5, p - 1) and order[-1] >= 3:
                        break
                except AssertionError:
                    pass
            else:
                line += "skipped, no clear gap"
                tol = None
            if tol:
                n = min(k, kt)
                diff = [j for j in range(n + 1) if w["dim"][j] != t["dim"][j]]
                eq = lambda i, j: abs(int(T.c[i] - T.c[j])) < K.ONE // 10 ** int(-tol / 2)
                line += f"classical order {order[-1]}; k <= {n}; words {w['dim'][:n + 1]}; "
                line += "trees the same; " if not diff else f"trees {t['dim'][:n + 1]}, DIFFERENT from k = {diff[0]}; "
                expl = all(T.A[i, i] == 0 for i in range(s))
                line += f"{'explicit' if expl else 'DIRK'}; dim F4 {w['dim'][4] if k >= 4 else '-'}, c4=c5 {eq(3, 4)}; dim Fh4 {r['dim'][4] if kr >= 4 else '-'}, c4'=c5' {eq(s - 4, s - 5)}"
        with open(OUT, "a") as h:
            h.write(line + "\n")
    L = OUT.read_text().splitlines()
    print(len(files), "files,", len(L), "done,", sum("skipped" in x for x in L), "skipped,", sum("trees the same" in x for x in L), "same,", sum("DIFFERENT" in x for x in L), "different")
