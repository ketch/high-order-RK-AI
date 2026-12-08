"""Exact cubic threshold and Jacobi-kernel checks in the accompanying note."""
import sympy as s

t, r = s.symbols("t r")
a, b, c = r, r**6, r**7
H = s.Poly(12*s.integrate((a-t)*(t-b)*(t-c), (t, 0, 1)), r)
Q = s.Rational
lo, hi = Q(78976,100000), Q(78978,100000)
assert H.count_roots(Q(788,1000), hi) == 1
assert H.eval(lo) < 0 < H.eval(hi)
# Interpolatory weight numerator at a node is int(t-u)(t-v) dt.
for u,v,sgn in [(b,c,1),(a,c,-1),(a,b,1)]:
    N = s.Poly(s.integrate((t-u)*(t-v),(t,0,1)),r)
    assert N.count_roots(lo,hi)==0 and sgn*N.eval(lo)>0
K = t*(429*t**6-1287*t**5+1485*t**4-825*t**3+225*t**2-27*t+1)
assert all(s.integrate(K*(1-t)**j,(t,0,1))==0 for j in range(1,7))
print('Cubic threshold, positive weights, and Jacobi kernel verified.')
