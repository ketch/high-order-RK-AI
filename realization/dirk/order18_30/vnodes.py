"""vnodes.py: the stages 13, 14 of a general-position end from v0 alone (hypothesis: U_8(12) = Q_2(v0), U_9(12) = T_9).
An explicit stage of order >= 9 with node y has a functional f on T_9 with f(Jw) = 0, f(tw) = y f(w) for w in W = Q_2(v0).
nodes(v0): the y in F_P for which such f != 0 exists (and its dimension).  Compared with the genuine stages of dumped ends."""
import sys
import modtools as M
from ustruct import J, tm, pad
def Q2(v0, P): return [v0, tm(v0, P), tm(tm(v0, P), P), J(v0, P), tm(J(v0, P), P), J(J(v0, P), P)]
def conds(W, y, P, k=9, K=None):
    rows = []
    for w in W:
        rows.append(pad(J(w, P), k))
        tw = pad(tm(w, P), k); ww = pad(w, k); rows.append([(a - y*b) % P for a, b in zip(tw, ww)])
    if K is not None: rows.append(pad(K, k))
    return rows
def fspace(W, y, P, K=None):   # functionals f on T_9 (as vectors f(t^1..t^9)) killing the conditions
    return M.nullspace(conds(W, y, P, 9, K), 9, P)
K9 = [1, -44, 616, -4004, 14014, -28028, 32032, -19448, 4862]
if __name__ == '__main__':
    for P, A, c in M.read_dumps(sys.argv[1])[:int(sys.argv[2])]:
        T = M.Tab(P, [r[:12] for r in A[:12]], c[:12]); Fs = T.F(9)
        U6 = T.U(6, 11, Fs)[0]; U8 = T.U(8, 12, Fs)[0]
        v0 = pad(U6[0], 6); W = Q2(v0, P)
        from ustruct import contained
        ok = contained(W, U8, P, 8) and len(U8) == 6
        nod = [(y, len(fspace(W, y, P))) for y in range(P) if fspace(W, y, P)]
        nodK = [y for y in range(P) if fspace(W, y, P, [x % P for x in K9])]
        print('U_8(12)=Q_2(v0):', ok, ' nodes y with f:', nod, ' with f(K9)=0 too:', nodK, ' actual c13, c14:', c[12:14])
