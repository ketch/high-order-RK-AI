#!/usr/bin/env python3
"""Write the odd-step GBS tableaux built by build_check.build (own construction) to methods/, layout a i j / b i."""
import build_check as bc

for p in range(3, 16, 2):
    s, A, b, chains, ns, w = bc.build(p)
    name = f'methods/s{s}_p{p}_d{p}_oddgbs_' + '_'.join(str(n) for n in ns if n > 1) + '_checkB_exact.txt'
    with open(name, 'x') as f:
        f.write(f'# {s} stages, classical order {p}, depth {p}: odd-step GBS (explicit midpoint, Euler start, no smoothing, '
                f'step numbers {ns}, h^2 extrapolation weights solved exactly)\n')
        f.write('# source: realization/checks/extrap_picard_b/build_check.py (check B, own construction); identical entry by '
                'entry to realization/parallel/extrap_picard/methods/\n')
        f.write(f'# residual: 0 (exact; all trees of order <= {p} verified over Q by build_check.py; every tree of order {p + 1} fails)\n')
        for (i, j) in sorted(A):
            f.write(f'a {i} {j} {A[(i, j)]}\n')
        for i in range(1, s + 1):
            f.write(f'b {i} {b[i]}\n')
    print('wrote', name)
