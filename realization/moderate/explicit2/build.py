"""Methods with K = 7 or 8: python3 build.py refined.json seeds.jsonl line out.txt [last_node, only for K = 7]
Both parts are built and tested alone, then joined. The order of the result is tested from the file by other programs."""
import json
from parts import *
from seedlin import hp_refine
import numpy as np

def stepanov():
    """Stepanov's method (doi:10.5281/zenodo.15429897): c, b, lower part of A; nine integers per number"""
    s3, s7 = mp.sqrt(3), mp.sqrt(7); al = mp.sqrt((7 + 2 * s7) / 21); be = mp.sqrt((7 - 2 * s7) / 21); B = [mpf(1), s3, s7, s3 * s7, al, be, s7 * al, s7 * be]
    L = [list(map(int, l.split())) for l in open('data/stepanov15_order10.txt') if l.strip()]; X = [mp.fsum(a * b for a, b in zip(map(mpf, r), B)) / r[8] for r in L]; assert len(X) == 135
    A = []; k = 30
    for i in range(15): A.append(X[k:k + i]); k += i
    assert all(abs(mp.fsum(r) - c) < TOL() for r, c in zip(A, X)); return A, X[15:30]

if __name__ == '__main__':
    D = json.load(open(sys.argv[1])); mp.mp.dps = D['dps']; e, K, I, br = D['e'], D['K'], D['I'], D['br']; w = [mpf(x) for x in D['first']]; v = [mpf(x) for x in D['v']]; mk = [mpf(x) for x in D['mk']]
    q = seedU(SEED[e], e - 3)[0]; r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, seedU(SEED[e], e), True); P.br = br; print("residual", mp.nstr(max(map(abs, r)), 3))
    S1, marks = build_first(K, w, cv8() if K == 7 else stepanov(), mpf(sys.argv[5]) if K == 7 else mk[2]); B1 = test_first(S1, K, marks)
    L = json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3]) - 1]); assert L['Q'] == SEED[e]
    seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True); print(" seed nodes", [mp.nstr(mp.fsum(r), 6) for r in seed[0]], "weights", [mp.nstr(x, 5) for x in seed[1]])
    S2, rho = build_second(P, T1, T2, T3, s6, seed, e); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho])
    A, b = join(S1, P.a, marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[4], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K + e + 3), "layout: a i j value, b i value (1-based)",
          "first part: dense order %d, seed: %s" % (K + 1, "Cooper and Verner, order 8, 11 stages" if K == 7 else "Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)"),
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326; structure suggested by D. K. Zhang's methods (dzhang314/RKResearch)", "candidate %s line %d" % (D['source'], D['line'])])
