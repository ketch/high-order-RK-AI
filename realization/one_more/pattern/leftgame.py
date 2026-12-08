"""The left game.  U[j] (1 <= j <= K): polynomials f, f(0) = 0, deg f <= j (coefficient vectors of t^1..t^j) killed by the functionals of all
rows of order >= j.  A stage of order j with node x needs a functional nu on t P_{j-1} that kills J U[j-1] and (t-x) U[j-1]."""
from gf import *
IV = [0]+[inv(d) for d in range(1, 60)]
class Game:
    def __init__(s, K):
        s.K = K; s.U = {j: [[int(i == k) for i in range(j)] for k in range(j)] for j in range(1, K+1)}; s.U[0] = []; s.log = []
    def copy(s):
        g = Game.__new__(Game); g.K = s.K; g.U = dict(s.U); g.log = list(s.log); return g
    def Jt(s, j, x):
        """rows spanning J U[j-1] + (t-x) U[j-1] in coordinates t^1..t^j"""
        u = s.U[j-1]
        return [[0]+[v[i]*IV[i+2] % P for i in range(len(v))] for v in u] + [[((v[i-1] if i else 0)-(x*v[i] if i < len(v) else 0)) % P for i in range(j)] for v in u]
    def rk(s, j, x): return rank(s.Jt(j, x)) if s.U[j-1] else 0
    def useful(s, j, x):
        """functionals possible at (j,x), modulo those that vanish on U[j]: returns basis of functionals (on t^1..t^j) and the number of independent ones on U[j]"""
        N = null(s.Jt(j, x), j); return N, rank([[dot(n, u) for u in s.U[j]] for n in N]) if N and s.U[j] else 0
    def add(s, j, x, nu):
        assert all(dot(nu, v) == 0 for v in s.Jt(j, x))
        for i in range(1, j+1):
            u = s.U[i]
            if not u: continue
            vals = [dot(nu[:i], v) for v in u]
            if any(vals): s.U[i] = [comb(c, u) for c in null([vals], len(u))]
        s.log.append((j, x, nu))
    def dims(s): return [len(s.U[j]) for j in range(1, s.K+1)]
    def special(s, j, d=None):
        """nodes x with rank of Jt(j,x) smaller than generic: gcd of some minors; returns polynomial whose roots are the special nodes"""
        u = s.U[j-1]; r = s.rk(j, 987654321987); gens = []
        rnd = random.Random(5)
        for _ in range(3):
            L = [[rnd.randrange(P) for _ in range(2*len(u))] for _ in range(r)]; Rm = [[rnd.randrange(P) for _ in range(r)] for _ in range(j)]
            xs = list(range(1, len(u)+2)); ys = []
            for x in xs:
                M = s.Jt(j, x); ys.append(det([[dot(a, b) for b in T(Rm)] for a in [comb(l, M) for l in L]]))
            gens.append(interp(xs, ys))
        g = gens[0]
        for h in gens[1:]: g = pgcd(g, h)
        return r, g
