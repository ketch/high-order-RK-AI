"""Numerical check of the quoted inequality (i-1/2)h < phi_i < ih, h = pi/(k+1/2), for the zeros cos(phi_i) of the Legendre polynomials P_k, k <= 200,
and of the recursion E' = 4h sqrt(E(1+E)) in NOTES, Theorem 3, step 4."""
import numpy as np, math
for k in range(2, 201):
    phi = np.sort(np.arccos(np.polynomial.legendre.leggauss(k)[0])); h = math.pi/(k + .5); i = np.arange(1, k + 1)
    assert (phi > (i - .5)*h).all() and (phi < i*h).all()
for h in (1/50, 1e-2, 1e-3, 1e-5, 1e-8):
    E = 1/h; n = 0
    while E > 72*h*h: E = 4*h*math.sqrt(E*(1 + E)); n += 1; assert n < 50
    print('h', h, 'steps', n, 'bound 2 + ceil(log2 log2(1/h))', 2 + math.ceil(math.log2(math.log2(1/h))))
print('ok')
