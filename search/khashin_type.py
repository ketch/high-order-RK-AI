"""Khashin's 'type' of an explicit RK method: r_k = dim B'_k = dim M'_k - dim M'_{k-1}.

Definitions (Khashin, CAMQ 2009; Numer. Algorithms 2013):
  extended matrix  At = [[A, 0], [b, 0]]  of size (s+1) x (s+1),  e = ones(s+1);
  for a rooted tree t of weight w(t) = (number of edges),
      Phi'_t = delta(t) * Phi_t(At) - (At e)^{*w(t)},
  delta(t) = prod over non-root vertices v of (w(t_v) + 1)  (so gamma(t) = delta(t) (w(t)+1));
  L'_k = span{Phi'_t : w(t) = k},  M'_k = L'_2 + ... + L'_k.
Ranks are computed in mpmath at 80 digits from the singular values; the gap is printed so the
rank decision can be inspected.

Usage: python3 khashin_type.py {stepanov|khashin|moenius:K} [tol_digits=20] [kmax=9]
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
sys.path.insert(0, HERE)
from rkorder import trees  # noqa: E402

mp.mp.dps = 80


def load(src):
    if src == "stepanov":
        sys.path.insert(0, os.path.join(HERE, ".."))
        cwd = os.getcwd()
        os.chdir(os.path.join(HERE, ".."))
        import verify_stepanov15 as V
        _, _, _, cn, bn, An = V.load("data/stepanov15_order10.txt")
        os.chdir(cwd)
        return [[mp.mpf(x) for x in row] for row in An], [mp.mpf(x) for x in bn]
    if src == "khashin":
        s = 13
        A = [[mp.mpf(0)] * s for _ in range(s)]
        b = [mp.mpf(0)] * s
        for line in open(os.path.join(DATA, "khashin13_order9_refined_S1.txt")):
            f = line.split()
            if not f or f[0] == "#":
                continue
            if f[0] == "a":
                A[int(f[1]) - 1][int(f[2]) - 1] = mp.mpf(f[3])
            elif f[0] == "b":
                b[int(f[1]) - 1] = mp.mpf(f[2])
        return A, b
    if src.startswith("moenius"):
        k = int(src.split(":")[1])
        d = json.load(open(os.path.join(DATA, "moenius13_order9_16_embeddings.json")))
        e = [e for e in d["embeddings"] if e["index"] == k][0]
        s = 13
        A = [[mp.mpf(0)] * s for _ in range(s)]
        b = [mp.mpf(0)] * s
        for name, v in e["coefficients"].items():
            if name[0] == "a":
                i, j = map(int, name[1:].split(","))
                A[i - 1][j - 1] = mp.mpf(v)
            else:
                b[int(name[1:]) - 1] = mp.mpf(v)
        return A, b
    raise ValueError(src)


def weight(t):
    return sum(1 + weight(u) for u in t)


def delta(t):
    d = 1
    for u in t:
        d *= (weight(u) + 1) * delta(u)
    return d


def main():
    src = sys.argv[1]
    tol_digits = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    A, b = load(src)
    s = len(b)
    n = s + 1
    At = [row + [mp.mpf(0)] for row in A] + [b + [mp.mpf(0)]]
    assert len(At) == n and all(len(r) == n for r in At)
    one = [mp.mpf(1)] * n
    Ae = [mp.fsum(At[i][j] for j in range(n)) for i in range(n)]

    phi = {}

    def Phi(t):
        if t not in phi:
            v = list(one)
            for u in t:
                w = Phi(u)
                Aw = [mp.fsum(At[i][j] * w[j] for j in range(n)) for i in range(n)]
                v = [x * y for x, y in zip(v, Aw)]
            phi[t] = v
        return phi[t]

    kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 9
    G = mp.zeros(n, n)          # Gram matrix of all generators so far: sum of v v^T
    dims = [0, 0]
    print(f"{src}: s = {s}, rank tolerance 1e-{tol_digits} relative to the largest singular value")
    for k in range(2, kmax + 1):
        for t in trees(k + 1):          # weight k  <=>  k+1 vertices
            p = Phi(t)
            v = [delta(t) * p[i] - Ae[i] ** k for i in range(n)]
            for i in range(n):
                if v[i]:
                    for j in range(n):
                        G[i, j] += v[i] * v[j]
        ev = sorted([abs(x) for x in mp.eigsy(G, eigvals_only=True)], reverse=True)
        sv = [mp.sqrt(x) for x in ev]
        top = sv[0]
        rank = sum(1 for x in sv if x > top * mp.mpf(10) ** (-tol_digits))
        gap = ""
        if 0 < rank < len(sv):
            gap = (f"   smallest kept {mp.nstr(sv[rank - 1] / top, 3)},"
                   f" largest dropped {mp.nstr(sv[rank] / top, 3)}")
        dims.append(rank)
        print(f"  k = {k:2d}: dim M'_k = {rank:2d}, r_k = {rank - dims[-2]}{gap}", flush=True)
    r = [dims[k] - dims[k - 1] for k in range(2, len(dims))]
    print(f"  type r_2..r_{kmax}: {r}, sum = {sum(r)}")


if __name__ == "__main__":
    main()
