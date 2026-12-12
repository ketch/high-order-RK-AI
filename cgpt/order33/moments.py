"""Enclose rational moment computations by solving certified nonsingular minors."""
from fractions import Fraction as F
from construct import ball, System, J, tx, nonzero


def transpose(rows):
    return list(map(list, zip(*rows)))


def pivot_columns(matrix):
    """Pick exact nonzero pivots using enclosures. A caller checks the rank."""
    M = [list(map(ball.Q, row)) for row in matrix]
    found = []
    for j in range(len(M[0])):
        i = len(found)
        if i == len(M):
            break
        k = max(range(i, len(M)), key=lambda k: abs(M[k][j].m))
        if not nonzero(M[k][j]):
            continue
        M[k], M[i] = M[i], M[k]
        found.append(j)
        for k in range(i+1, len(M)):
            v = M[k][j] / M[i][j]
            for h in range(j+1, len(M[0])):
                M[k][h] -= v * M[i][h]
    assert len(found) == min(len(M), len(M[0])), ('rank',len(M),len(M[0]),len(found))
    return found


def nullbasis(matrix, n):
    if not matrix:
        return [[ball.Q(int(j == i)) for j in range(n)] for i in range(n)]
    cols = pivot_columns(matrix)
    if len(cols) == n:
        return []
    free = [i for i in range(n) if i not in cols]
    C = [[r[j] for j in cols] for r in matrix]
    B = [[-r[j] for j in free] for r in matrix]
    solved = ball.solve(C, B)
    vectors = []
    for i,j in enumerate(free):
        v = [ball.Q(int(k==j)) for k in range(n)]
        for k, a in zip(cols,solved):
            v[k] = a[i]
        vectors.append(v)
    return vectors


def linear(w, rows):
    return [sum((a*v for a,v in zip(w,col)),ball.Q(0)) for col in zip(*rows)]


class MomentSystem(System):
    def U(self,j):
        return nullbasis([f for f,_ in self.avail(j)], j+1)

    def row(self,j,target):
        pairs = self.avail(j)
        columns = [list(map(ball.Q, f)) for f,_ in pairs]
        ids = pivot_columns(transpose(columns))
        rows = pivot_columns([columns[k] for k in ids])
        C = [[columns[k][i] for k in ids] for i in rows]
        w = [v for v, in ball.solve(C, [[ball.Q(target[i])] for i in rows])]
        fs = [columns[k] for k in ids]
        assert all((v-t).has0() for v,t in zip(linear(w,fs),target))
        stage_rows = [pairs[k][1] for k in ids]
        return [sum((a*r[i] for a,r in zip(w,stage_rows) if i < len(r)),ball.Q(0))
                for i in range(self.n)]

    def generic(self, degrees):
        for i,j in enumerate(degrees):
            x = F(3+(37*i)%89,97)
            eqs = [v for u in self.U(j-1) for v in (J(u),tx(u,x))]
            N = nullbasis(eqs,j+1)
            w = [F(1 + ((17+i)*(k+1)**2 + 19*k) % 101,97) for k in range(len(N))]
            self.stage(x,j,linear(w,N))

    def prepare(self,x,j,opts,index):
        U = self.U(j-1)
        eqs = [[sum((a*b for a,b in zip(t,f)),ball.Q(0)) for f in opts]
               for u in U for t in (J(u),tx(u,x))]
        # Fix the distinguished coefficient. Other free parameters are one,
        # and a certified minor determines the pivot coefficients.
        others = [i for i in range(len(opts)) if i!=index]
        w = [ball.Q(1) for _ in opts]
        if eqs:
            cols = [others[i] for i in pivot_columns([[r[k] for k in others] for r in eqs])]
            assert len(cols)==len(eqs)
            free = [i for i in range(len(opts)) if i not in cols]
            sol = ball.solve([[r[i] for i in cols] for r in eqs],
                             [[-sum((r[k] for k in free),ball.Q(0))] for r in eqs])
            for k,(a,) in zip(cols,sol):
                w[k]=a
        f = linear(w,opts)
        self.stage(x,j,f)
        return f
