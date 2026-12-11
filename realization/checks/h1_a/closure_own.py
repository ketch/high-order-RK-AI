"""closure_own.py (checker A of realization/h1): own implementation of the closure test of growth14 NOTES 3.1 for the
states of random distinct-node plays, written from the definition (not from h1_relax.py):
  S_0 = 0, S_(r+1) = S_r + {f in W1*: exists node c and g in S_r with f((t-c)w) = 0, f(Jw) = g(w), g(Jw) + g(tw) = c g(w), w in W}.
Polynomials as coefficient vectors (index i = coefficient of t^i), as in checker B's game engine; linear algebra from
checks/growth14_a/myclosure.py.  The states are regenerated with checker B's generator (chk_search7.random_play_states), the
same seeds as h1/run2.sh, and the closure dimension is compared with the 'closure' column of the h1 logs.
Usage: python3 -B closure_own.py k q nplays seed h1log out.log"""
import sys, os, random, re
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'growth14_a'))
sys.path.insert(0, os.path.join(here, '..', 'relaxed_games_b'))
import myclosure as MC
from chk_search7 import random_play_states

def opJ(F, v):
    out = [0] * (len(v) + 1)
    for i, a in enumerate(v): out[i + 1] = F.norm(F.frac(1, i + 1) * a)
    return out
def opT(v): return [0] + list(v)

def closure(F, W, W1, nodes):
    n = len(W1[0]) + 1
    pad = lambda v: list(v) + [0] * (n - len(v))
    B = MC.echelon(F, [pad(u) for u in W1])[0]; n1 = len(B); x = len(W)
    Ic = [MC.coords(F, B, pad(w)) for w in W]
    Jc = [MC.coords(F, B, pad(opJ(F, w))) for w in W]
    Tc = [MC.coords(F, B, pad(opT(w))) for w in W]
    S = []
    while True:
        new = list(S); m = len(S)
        for c in nodes:
            rows = []
            for I, J, T in zip(Ic, Jc, Tc):
                rows.append([F.norm(t - c * i) for t, i in zip(T, I)] + [0] * m)                          # f((t-c)w) = 0
                rows.append(list(J) + [F.norm(-sum(s * i for s, i in zip(Sl, I))) for Sl in S])           # f(Jw) = g(w)
                rows.append([0] * n1 + [F.norm(sum(s * (j + t - c * i) for s, j, t, i in zip(Sl, J, T, I))) for Sl in S])  # g in G_c
            new += [v[:n1] for v in MC.kernel(F, rows, n1 + m)]
        R = MC.echelon(F, new)[0] if new else []
        if len(R) == len(S):
            rW = MC.rank(F, [[sum(f[r] * I[r] for r in range(n1)) % F.P for I in Ic] for f in S]) if S else 0
            return len(S), rW
        S = R

if __name__ == '__main__':
    k, q, npl, seed = map(int, sys.argv[1:5]); h1log, out = sys.argv[5], sys.argv[6]
    ref = {}
    pat = re.compile(r'play (\d+) s (\d+) j (\d+) \(x,kappa\)=\((\d+),(\d+)\) .* closure (\d+)/(\d+) closA (\d+)/(\d+)')
    for line in open(h1log):
        mm = pat.match(line)
        if mm: ref[tuple(map(int, mm.groups()[:3]))] = tuple(map(int, mm.groups()[3:]))
    F = MC.Field(q); rng = random.Random(seed); f = open(out, 'x')
    nok = nbad = 0
    for p in range(npl):
        for s, U in enumerate(random_play_states(k, q, rng), 1):
            for j in range(k - 1):
                key = (p, s, j)
                if key not in ref: continue
                A, B = U[j], U[j + 1]
                cl, clA = closure(F, A, B, range(q))
                x, kap, c0, n0, ca, xa = ref[key]
                ok = (cl, clA) == (c0, ca) and (len(A), len(B) - len(A) - 1) == (x, kap)
                nok += ok; nbad += (not ok)
                if not ok or x > 2 * kap:
                    print('play %d s %d j %d (x,kappa)=(%d,%d) own closure %d/%d rank on U_j %d  h1 log %d/%d %d  %s' %
                          (p, s, j, len(A), len(B) - len(A) - 1, cl, len(B), clA, c0, n0, ca, 'AGREE' if ok else 'DIFFER'), file=f, flush=True)
    print('states compared %d, agree %d, differ %d (log entries %d)' % (nok + nbad, nok, nbad, len(ref)), file=f)
