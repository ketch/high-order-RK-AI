"""Checker A: the independent evaluator vanishes at known methods (exact at Butcher's (5,5); 200-digit at stored
refined methods), and its eliminated beta agrees with the beta stored in the method files.
Usage: python3 test_methods.py METHODFILE p [cat]"""
import sys, os
from fractions import Fraction as F
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_eval import eliminated_residuals, is_cat, trees, size

mp.mp.dps = 200


def parse_tree(sx):
    # stored format: [] is the one-vertex tree, [[]] = root with one leaf child, etc.
    sx = sx.replace(" ", "")
    pos = 0

    def rec():
        nonlocal pos
        assert sx[pos] == "["
        pos += 1
        ch = []
        while sx[pos] != "]":
            ch.append(rec())
            if sx[pos] == ",":
                pos += 1
        pos += 1
        return tuple(sorted(ch))
    t = rec()
    assert pos == len(sx)
    return t


def load(fn):
    a, b, beta = {}, {}, {}
    s = 0
    for line in open(fn):
        if line.startswith("#") or not line.strip():
            continue
        w = line.split()
        if w[0] == "a":
            a[int(w[1]), int(w[2])] = mp.mpf(w[3]); s = max(s, int(w[1]))
        elif w[0] == "b":
            b[int(w[1])] = mp.mpf(w[2]); s = max(s, int(w[1]))
        elif w[0] == "beta":
            beta[parse_tree(" ".join(w[1:-1]))] = mp.mpf(w[-1])
    A = [[a.get((i, j), mp.mpf(0)) for j in range(1, s + 1)] for i in range(1, s + 1)]
    return A, [b.get(i, mp.mpf(0)) for i in range(1, s + 1)], beta


if __name__ == "__main__":
    if sys.argv[1] == "butcher":
        A = [[F(0)] * 5 for _ in range(5)]
        A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
        A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
        b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
        for p in (5, 6):
            out = eliminated_residuals(A, b, p, F(1), F(0))
            nz = {n: sum(1 for v in out[n].values() if v != 0) for n in out}
            print(f"Butcher (5,5), p = {p}: nonzero eliminated residuals per order {nz}")
        sys.exit()
    fn, p = sys.argv[1], int(sys.argv[2])
    cat = len(sys.argv) > 3 and sys.argv[3] == "cat"
    A, b, bst = load(fn)
    for mode in (["cat", "full"] if cat else ["full"]):
        keep = is_cat if mode == "cat" else (lambda t: True)
        out, beta = eliminated_residuals(A, b, p, mp.mpf(1), mp.mpf(0), keep=keep, return_beta=True)
        mx = {n: float(max([abs(v) for v in out[n].values()] or [0])) for n in out}
        cnt = sum(len(out[n]) for n in out)
        line = f"{os.path.basename(fn)} [{mode}] {cnt} eliminated equations; max |res| per order: " + \
            ", ".join(f"{n}:{mx[n]:.1e}" for n in sorted(mx))
        if mode != "full" or not cat:
            db = max([float(abs(beta[t] - bst[t])) for t in beta if t in bst and size(t) < p] or [0])
            nb = sum(1 for t in beta if t in bst and size(t) < p)
            line += f"; beta vs file: {nb} trees, max diff {db:.1e}"
        print(line)
