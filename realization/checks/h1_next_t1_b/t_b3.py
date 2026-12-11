"""B3: polynomials u (order r, degree d) with t u'' = (r - 1) u' + be (t u' - d u), so t u'' lies in <u, u', t u'>"""
from fractions import Fraction as Fr
import kx
for r, d, be in [(2, 6, Fr(1)), (3, 8, Fr(-2)), (2, 9, Fr(1, 3))]:
    L = d + 3
    u = [Fr(0)] * L; u[r] = Fr(1)
    for k in range(r + 1, d + 1): u[k] = u[k - 1] * be * (k - 1 - d) / (k * (k - r))
    du = kx.Dp(u); tdu = kx.tmul(du)[:L]; tu2 = kx.tmul(kx.Dp(du))[:L]
    rhs = [(r - 1) * a + be * (b - d * c) for a, b, c in zip(du, tdu, u)]
    print('r=%d d=%d be=%s: deg u = %d, identity holds: %s, rank<u,u\',tu\',tu\'\'> = %d' % (
        r, d, be, kx.deg(u), tu2 == rhs, kx.rank([u, du, tdu, tu2], L)))
