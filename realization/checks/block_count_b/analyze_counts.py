"""Analysis of the count tables and stage bounds (check B of block_count). Reads only files of this folder (tables/, results/),
plus, for comparison only, the checker tables of ../constants_diag_b/tables and the author's result files ../../block_count/res
(numbers compared, no code imported)."""
import json
import os
import numpy as np

AUTH = '../../block_count/res'
CDB = '../constants_diag_b/tables'


def load_table(path):
    T = {}
    for l in open(path):
        g, h, n = map(int, l.split())
        T[g, h] = n
    return T


def load_B(path):
    d = json.load(open(path))
    return {int(p): v for p, v in d['R'].items()}, d


def main():
    T = {s: load_table(f'tables/T_{s}_80.txt') for s in ('stored', 'blkhalf', 'bud0', 'bud1', 'bud3', 'bud10')}
    print("== tables g + h <= 80 ==")
    print("bud0 == blkhalf (all g, h >= 1):", T['bud0'] == T['blkhalf'])
    for s in ('stored', 'blkhalf'):
        other = load_table(f'{CDB}/T_{s}_80.txt')
        common = [k for k in other if k in T[s]]
        print(f"{s}: equal to constants_diag check B table at {sum(T[s][k] == other[k] for k in common)} of {len(common)} pairs")
    for s in ('stored', 'bud0', 'bud1', 'bud3', 'bud10'):
        f = f'{AUTH}/{s}_S80_K2500.json'
        A = json.load(open(f))['T']
        nd = neq = 0
        for (g, h), v in T[s].items():
            if g < len(A) and h < len(A[g]) and A[g][h] < 10**9:
                nd += 1
                neq += (A[g][h] == v)
        print(f"{s}: equal to the author's stored table at {neq} of {nd} pairs (pairs present in the author's array)")
    # hand bound
    viol = [(g, h, n) for (g, h), n in T['bud0'].items() if n > g * g + g * h + 3 * g + 2 * h + 1]
    print("bud0 <= g^2 + gh + 3g + 2h + 1 on all", len(T['bud0']), "pairs (g, h >= 1, g + h <= 80): violations", viol[:5], len(viol))
    slack = min(g * g + g * h + 3 * g + 2 * h + 1 - n for (g, h), n in T['bud0'].items())
    print("   least slack:", slack)
    ex = [(g, h) for (g, h), n in T['bud0'].items() if g >= 10 and h >= 10 and n != g * g + g * h + h - 1]
    nex = sum(1 for (g, h) in T['bud0'] if g >= 10 and h >= 10)
    print(f"bud0 = g^2 + gh + h - 1 for 10 <= g, h: exceptions {len(ex)} of {nex}")
    # relation N_R = min(N_gen, N_0 + R)
    print("== min(N_R, N_gen) = min(N_gen, N_0 + R) ==")
    for S in (40, 80):
        for R in (1, 2, 3, 5, 10, 20):
            p = f'tables/T_bud{R}_{S}.txt'
            if not os.path.exists(p):
                continue
            TR = load_table(p)
            Tg = load_table(f'tables/T_stored_{S}.txt') if S == 40 else T['stored']
            T0 = load_table(f'tables/T_bud0_{S}.txt') if S == 40 else T['bud0']
            pairs = [k for k in TR if k[0] >= 2 and k[1] >= 2]
            bad = [k for k in pairs if min(TR[k], Tg[k]) != min(Tg[k], T0[k] + R)]
            eqR = sum(1 for k in pairs if TR[k] == T0[k] + R)
            capped = sum(1 for k in pairs if TR[k] == Tg[k] and TR[k] < T0[k] + R)
            bigger = [k for k in pairs if TR[k] > Tg[k]]
            print(f"S={S} R={R}: pairs (g,h>=2) {len(pairs)}; relation fails at {len(bad)} {bad[:5]}; N_R = N_0 + R at {eqR}; "
                  f"N_R = N_gen < N_0 + R at {capped}; N_R > N_gen at {len(bigger)}")
    # stage bounds
    print("== stage bounds (table g + h <= 80, KMAX 2500) ==")
    B = {}
    for s in ('stored', 'blkhalf', 'bud0', 'bud1', 'bud3', 'bud10'):
        B[s], meta = load_B(f'results/B_{s}_80.json')
        Bs, _ = load_B(f'results/Bstrict_{s}_80.json')
        diff = [p for p in B[s] if B[s][p] != Bs[p]]
        print(f"{s}: orders {min(B[s])}..{max(B[s])}; strict (outside pairs forbidden) differs at {len(diff)} orders {diff[:5]}; "
              f"max increment on path {meta['maxinc']}, pairs outside table on path {meta['pairs_outside_table']}")
    print("bud0 == blkhalf at all orders 20..5000:", all(B['bud0'][p] == B['blkhalf'][p] for p in range(20, 5001)))
    for s in ('stored', 'bud0', 'bud1', 'bud3', 'bud10'):
        A = json.load(open(f'{AUTH}/{s}_S80_K2500.json'))['R']
        A = {int(p): v for p, v in A.items()}
        nd = [p for p in range(20, 5001) if A.get(p) != B[s][p]]
        print(f"{s}: author's S_lb equal at {4981 - len(nd)} of 4981 orders 20..5000; differing {nd[:5]}")
    ps = (40, 50, 60, 80, 100, 150, 200, 300, 500, 1000, 2000, 5000)
    print("p      " + " ".join(f"{p:>7d}" for p in ps))
    for s, lab in (('stored', 'general'), ('bud10', 'pi<=10'), ('bud3', 'pi<=3'), ('bud1', 'pi<=1'), ('bud0', 'pi=0')):
        print(f"{lab:8s}" + " ".join(f"{B[s][p]:>7d}" for p in ps))
    for s in ('bud0', 'bud1', 'bud3', 'bud10'):
        above = [p for p in range(20, 5001) if B[s][p] > B['stored'][p]]
        first = min(above)
        notabove = [p for p in range(first, 5001) if B[s][p] <= B['stored'][p]]
        below = [p for p in range(20, 5001) if B[s][p] < B['stored'][p]]
        print(f"{s}: first order with S_lb > general: {first}; orders >= {first} where not larger: {notabove[:10]} ({len(notabove)}); "
              f"orders where smaller than general: {len(below)}")
    print("== fits S_lb(p) = a p^(3/2) + b p + c ==")
    for lo, hi in ((1000, 5000), (2000, 5000), (500, 2000)):
        for s in ('stored', 'bud0', 'bud1', 'bud3', 'bud10'):
            p = np.arange(lo, hi + 1, dtype=float)
            y = np.array([B[s][int(v)] for v in p], dtype=float)
            M = np.stack([p ** 1.5, p, np.ones_like(p)], axis=1)
            coef, *_ = np.linalg.lstsq(M, y, rcond=None)
            print(f"[{lo},{hi}] {s:7s} a = {coef[0]:.4f}  b = {coef[1]:.3f}  c = {coef[2]:.1f}")
        print()
    print("1/3 =", 1 / 3, " 1/(3 sqrt 2) =", 1 / (3 * 2 ** 0.5))


if __name__ == '__main__':
    main()
