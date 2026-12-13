"""Positive/negative control for certcheck.c: random small cofactors T (Python ints), G = F*T mod p computed
here with dict arithmetic, written in Singular's output format (comma-terminated, '*' and '^').
Usage: python3 mk_synth.py INPUT_FOLDER CHART(Y|z) NG OUTPREFIX"""
import sys, random
from polys import load
p = 1073741789
W, D, E, R1, lcD = load(sys.argv[1])
chart, nG, pre = sys.argv[2], int(sys.argv[3]), sys.argv[4]
def zc(P):
    d = max(e[0] for e in P); return {(d - e[0], e[1], e[2]): v for e, v in P.items()}
F = [W, D, E, R1] if chart == "Y" else [zc(W), zc(D), zc(E), zc(R1), {(10, 0, 0): 1}]
names = ("Y", "c", "b") if chart == "Y" else ("z", "c", "b")
random.seed(7)
def show(P):
    out = ""
    for e, v in sorted(P.items(), reverse=True):
        v %= p
        if v > p // 2: v -= p          # Singular-like symmetric residues
        mon = "*".join(n + ("^%d" % k if k > 1 else "") for n, k in zip(names, e) if k)
        t = (str(v) + ("*" + mon if mon else "")) if (v != 1 or not mon) else mon
        if v == -1 and mon: t = "-" + mon
        out += t if t.startswith("-") or not out else "+" + t
    return out or "0"
T = [[{} if random.random() < 0.2 else {(random.randint(0, 3), random.randint(0, 4), random.randint(0, 4)): random.randrange(1, p) for _ in range(random.randint(1, 4))} for j in range(nG)] for i in range(len(F))]
G = []
for j in range(nG):
    acc = {}
    for i in range(len(F)):
        for e1, v1 in F[i].items():
            for e2, v2 in T[i][j].items():
                e = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2]); acc[e] = (acc.get(e, 0) + v1 * v2) % p
    G.append({e: v for e, v in acc.items() if v})
open(pre + "_G.txt", "w").write(",\n".join(show(g) for g in G) + "\n")
open(pre + "_T.txt", "w").write("".join(show(T[i][j]) + ",\n" for i in range(len(F)) for j in range(nG)))
print("written", pre)
