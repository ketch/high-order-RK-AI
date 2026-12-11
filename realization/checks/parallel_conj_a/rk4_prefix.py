"""Exact test: do the first 3 levels of the classical RK4 (depth 4, order 4) admit weights of order 3?
(Is a depth-p method of order p always 'containing' a depth-(p-1) method of order p-1?)"""
from fractions import Fraction as F
from check_conj import trees_up_to, gamma, Weights, levels
from trunc_gbs import solve_ls_exact
A = {(2, 1): F(1, 2), (3, 2): F(1, 2), (4, 3): F(1)}
b = {1: F(1, 6), 2: F(1, 3), 3: F(1, 3), 4: F(1, 6)}
trees = trees_up_to(5)
W = Weights(4, A, b, F(0), F(1))
print('RK4: violated conditions per order 1..5:',
      [sum(W.bphi(t) != F(1, gamma(t)) for t in trees[n]) for n in range(1, 6)], '; levels', levels(4, A))
W3 = Weights(3, {k: v for k, v in A.items() if k[0] <= 3}, {}, F(0), F(1))
for p in (2, 3):
    rows = [W3.Phi(t) for n in range(1, p + 1) for t in trees[n]]
    rhs = [F(1, gamma(t)) for n in range(1, p + 1) for t in trees[n]]
    d, status = solve_ls_exact(rows, rhs)
    print(f'stages on levels 0..2 (3 stages), order {p}: {status}', d if d else '')
