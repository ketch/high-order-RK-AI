"""nodes_used.py P k chains: run the closure of closure.py and print, per round, the nodes c that enlarge it (diagnostic)."""
import sys, ast
import closure as C, closure2 as C2
P = C.P; k = int(sys.argv[2]); ch = ast.literal_eval(sys.argv[3]); D = k + 1
W, W1 = C2.config(k, ch, D); x, n1 = len(W), len(W1)
Jm = [C.solve_coords(W1, C.Jop(w, D)) for w in W]; Tm = [C.solve_coords(W1, C.Top(w, D)) for w in W]; Im = [C.solve_coords(W1, w) for w in W]
S = []
for rnd in range(20):
    new = list(S); used = []
    for c in range(P):
        m = len(S); n = n1 + m; rows = []
        for wi in range(x):
            rows.append([(Tm[wi][q] - c * Im[wi][q]) % P for q in range(n1)] + [0] * m)
            rows.append([Jm[wi][q] for q in range(n1)] + [(-sum(S[l][q] * Im[wi][q] for q in range(n1))) % P for l in range(m)])
            rows.append([0] * n1 + [sum(S[l][q] * (Jm[wi][q] + Tm[wi][q] - c * Im[wi][q]) for q in range(n1)) % P for l in range(m)])
        vs = [v[:n1] for v in C.nullspace(rows, n)]
        before = C.rank(new) if new else 0
        new += vs
        if (C.rank(new) if new else 0) > before: used.append((c, C.rank(new) - before))
    R, _ = C.rref(new) if new else ([], [])
    print('round', rnd, 'dim', len(R), 'nodes enlarging (c, +dim):', used)
    if len(R) == len(S): break
    S = R
print('x =', x, 'dim W1 =', n1, 'closure =', len(S))
