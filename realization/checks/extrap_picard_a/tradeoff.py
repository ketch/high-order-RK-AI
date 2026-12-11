"""Check of the depth/processor trade-off P(p, D) <= ceil(T/(D-1)) (check A of extrap_picard, 2026-12-11).

GBS(2,...,2r) (p = 2r): chains of n-1 = 1, 3, ..., 2r-1 stages, T = r^2.
odd-step GBS(1,3,...,2r-1) (p = 2r-1): chains of n-1 = 0, 2, ..., 2r-2 stages, T = r(r-1).
For every D in p..p+12 build the wrap-around schedule (check_tableau.mcnaughton) on abstract chains
and verify: stage k of a chain at a step >= k, steps strictly increasing along each chain, all in
1..D-1, at most ceil(T/(D-1)) stages per step. (The only dependencies of chain stages are on
earlier stages of the same chain and on stage 1 at step 0.)
"""
from math import ceil
from check_tableau import mcnaughton

count = 0
for r in range(1, 13):
    for kind, p, lens in (("GBS", 2 * r, [2 * k - 1 for k in range(1, r + 1)]),
                          ("odd", 2 * r - 1, [2 * k - 2 for k in range(1, r + 1)])):
        T = sum(lens)
        if T == 0:
            continue
        for D in range(p, p + 13):
            chains, nxt = [], 2
            for L in sorted(lens, reverse=True):
                chains.append(list(range(nxt, nxt + L)))
                nxt += L
            chains = [c for c in chains if c]
            st = mcnaughton(chains, D)
            P = ceil(T / (D - 1))
            for c in chains:
                steps = [st[i] for i in c]
                assert all(1 <= x <= D - 1 for x in steps)
                assert all(steps[k] >= k + 1 for k in range(len(steps)))
                assert all(steps[k] < steps[k + 1] for k in range(len(steps) - 1))
            width = [sum(1 for v in st.values() if v == k) for k in range(1, D)]
            assert max(width) <= P, (kind, p, D, width, P)
            assert len(st) == T
            count += 1
print(f"trade-off schedules verified: {count} cases (r = 1..12, D = p..p+12, both families)")
print("examples: odd p=15: D=15 ->", ceil(56 / 14), "D=19 ->", ceil(56 / 18), "D=29 ->", ceil(56 / 28),
      "; GBS p=16: D=16 ->", ceil(64 / 15), "D=17 ->", ceil(64 / 16))
