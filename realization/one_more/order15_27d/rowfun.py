"""Functional spaces of the rows of order >= k supported on the stages 1..s, for ends realized over F_q with modq.realize_end
of ../order15_27c (copied as modq.py next to this file on the workstation).  Prints, for s = 5..11, the space M_5(s) on V_5
and whether f''(1) and f(1)-f'(1) (unit scale) lie in it.  usage: python3 rowfun.py q b c d"""
import sys, numpy as np, modq
q, b, c, d = map(int, sys.argv[1:5])
path = [(4, 2), (5, b), (5, c), (6, c), (6, 0), (7, d)]
states, died = modq.realize_end(q, 1, path, maxstates=50)
print('q', q, 'path', path, 'states', len(states), 'died at', died, flush=True)
dpp1 = [0, 0, 2, 6, 12, 20]; dd = [0, 0, -1, -2, -3, -4]       # on t^0..t^5: f''(1); f(1) - f'(1) = sum (1-j) v_j
for S in states[:3]:
    if len(S.U(5)) == 0: continue
    for s in range(3, S.n + 1):
        T = S.copy(); T.n = s; T.A = S.A[:s, :s].copy(); T.c = S.c[:s]; T.z = S.z[:s]; T._cache = {}
        F = [psi[1:6] for r, psi in T.rowspace(5)]
        F = np.array(F, dtype=np.int64).reshape(-1, 5) % q
        rk = modq.rank(F, q) if len(F) else 0
        ins = lambda f: (modq.rank(np.vstack([F, np.array(f[1:6]) % q]), q) == rk) if len(F) else False
        print('  stages 1..%d: dim M_5 = %d, f\'\'(1) in: %s, f(1)-f\'(1) in: %s' % (s, rk, ins(dpp1), ins(dd)))
    print('  U(5):', S.U(5).tolist())
    # functionals of all orders 3..7 on the stages 1..s, for the first type-A state
    for S in states:
        if len(S.U(5)) == 0: continue
        for s in range(3, S.n + 1):
            T = S.copy(); T.n = s; T.A = S.A[:s, :s].copy(); T.c = S.c[:s]; T.z = S.z[:s]; T._cache = {}
            dims = []
            for k in range(2, 8):
                F = [psi[1:k + 1] for r, psi in T.rowspace(k)]
                dims.append(modq.rank(np.array(F, dtype=np.int64).reshape(-1, k) % q, q) if F else 0)
            print('  s=%d node %d: dim M_k(s) on V_k, k=2..7: %s' % (s, S.c[s - 1], dims))
        break
