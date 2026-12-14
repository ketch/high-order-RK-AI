"""Bidegrees of the scale equations, of the primitive moment vector and of the pair (t,u)
defining T, from the own derivation in sources.py; then the bounds of the proposal."""
import sys
import sympy as sp
from sources import derive, bidegree_fixed_c, c

def primitive_vector(exprs, x, y):
    dens = [sp.fraction(sp.together(e))[1] for e in exprs]
    L = sp.Integer(1)
    for d_ in dens:
        L = sp.lcm(L, d_)
    nums = [sp.Poly(sp.cancel(e * L), x, y) for e in exprs]
    g = nums[0]
    for nu in nums[1:]:
        g = sp.gcd(g, nu)
    nums = [nu.quo(g) for nu in nums]
    return nums, sp.factor(L), sp.factor(g.as_expr())

def bideg(p, x, y):
    return (p.degree(x), p.degree(y))

if __name__ == '__main__':
    for st in sys.argv[1:] or ['Ia', 'Ib', 'IIa']:
        d = derive(st)
        x, y = d['x'], d['y']
        bP, bQ = bidegree_fixed_c(d['P'], x, y), bidegree_fixed_c(d['Q'], x, y)
        (r, s_), (u_, v_) = bP, bQ
        degc = r * v_ + s_ * u_
        nums, L, g = primitive_vector(d['mom'], x, y)
        bm = [bideg(p, x, y) for p in nums]
        mx = (max(b_[0] for b_ in bm), max(b_[1] for b_ in bm))
        print(f'{st}: coordinates ({x},{y})')
        print(f'  scale equations: deg_c = 6, 7; bidegrees P {bP}, Q {bQ}; isolated-intersection bound rv+su = {degc}')
        print(f'  moments n1..n6 cleared by {L}, common factor removed {g}; bidegrees {bm}; max {mx}')
        if d['tpair']:
            tn, td = d['tpair']
            print(f'  T = t/u: bidegree t {bideg(tn, x, y)}, u {bideg(td, x, y)}; t = {sp.factor(tn.as_expr())}; u = {sp.factor(td.as_expr())}')
        print(f'  s = {sp.factor(d["sol"][sp.Symbol("s")])}')
        print(f'  beta = {sp.factor(d["sol"][sp.Symbol("beta")])}')
        sys.stdout.flush()
