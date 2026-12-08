"""Order 17 with 37 stages: python3 build17.py refined.json seeds.jsonl line last_node out.txt
Both parts are built and tested alone, then joined. The order of the result is tested from the file by other programs."""
import json
from parts import *
from seedlin import hp_refine, unpack
import numpy as np
D = json.load(open(sys.argv[1])); mp.mp.dps = D['dps']; e, K, I, br = D['e'], D['K'], D['I'], D['br']; w = [mpf(x) for x in D['first']]; v = [mpf(x) for x in D['v']]
mk = w[:2]; q = seedU(SEED[e], e - 3)[0]; r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, seedU(SEED[e], e), True); P.br = br; print("residual", mp.nstr(max(map(abs, r)), 3))
S1, marks = build_first(K, w, cv8(), mpf(sys.argv[4])); B1 = test_first(S1, K, marks)
L = json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3]) - 1]); assert L['Q'] == SEED[e]
seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True); print(" seed nodes", [mp.nstr(mp.fsum(r), 6) for r in seed[0]], "weights", [mp.nstr(x, 5) for x in seed[1]])
S2, rho = build_second(P, T1, T2, T3, s6, seed, e); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho])
A, b = join(S1, P.a, marks, B1, K, S2, rho, B2, P, e)
write(sys.argv[5], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K + e + 3), "layout: a i j value, b i value (1-based)",
      "first part: seed Cooper and Verner (order 8, 11 stages), dense order 8 with 18 stages; second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326",
      "structure suggested by D. K. Zhang's methods (dzhang314/RKResearch); candidate %s line %d" % (D['source'], D['line'])])
