"""[X] Hairer 1977, p. 297 ("Ordre 6"): formulas of the one-parameter family with nodes 0, a, 1/2, 1-a, 1,
typed from the printed page; compare with stored method files entry by entry (exact rationals)."""
import sys
from fractions import Fraction as F
from sympy import Rational, symbols, simplify, solve, together, factor
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'rkn') + '/'

def fam(a):
    a = F(a)
    q = 5*a**2 - 5*a + 1
    r = 10*a**2 - 10*a + 1
    A = {}
    A[(2,1)] = a**2/2
    A[(3,1)] = (5*a-1)*(6*a**2-6*a+1)/(48*a*q)
    A[(3,2)] = (1-3*a)*(1-2*a)/(48*a*q)
    A[(4,1)] = (1-a)/(6*a)*(1-9*a+29*a**2-24*a**3)
    A[(4,2)] = -(1-a)/(6*a)*(1-2*a)*(1-6*a)
    A[(4,3)] = F(2,3)*(1-a)*(1-2*a)*(1-3*a)
    A[(5,1)] = (1-3*a)*(1-4*a)/(6*a*r)
    A[(5,2)] = (1-a)*(24*a**3-29*a**2+9*a-1)/(6*a*r*(1-2*a)**2)
    A[(5,3)] = 2*(1-a)*(1-5*a)*(6*a**2-6*a+1)/(3*r*(1-2*a)**2)
    A[(5,4)] = -a**2/(2*r*(1-2*a)**2)
    c = [F(0), a, F(1,2), 1-a, F(1)]
    d = [None]*5
    d[0] = d[4] = -r/(60*a*(1-a))
    d[1] = d[3] = 1/(60*a*(1-a)*(1-2*a)**2)
    d[2] = 8*q/(15*(1-2*a)**2)
    b = [d[i]*(1-c[i]) for i in range(5)]
    return A, c, d, b

def read(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        f = line.split(); v = F(f[-1])
        if f[0] == 'a': A[(int(f[1]), int(f[2]))] = v
        else: {'c': c, 'd': d, 'b': b}[f[0]][int(f[1])] = v
    return A, c, d, b

def compare(alpha, fn):
    A, c, d, b = fam(alpha)
    A2, c2, d2, b2 = read(fn)
    bad = []
    for i in range(2, 6):
        for j in range(1, i):
            if A.get((i,j), F(0)) != A2.get((i,j), F(0)): bad.append(('a', i, j, A[(i,j)], A2.get((i,j))))
    for i in range(1, 6):
        if c[i-1] != c2[i]: bad.append(('c', i, c[i-1], c2[i]))
        if d[i-1] != d2[i]: bad.append(('d', i, d[i-1], d2[i]))
        if b[i-1] != b2[i]: bad.append(('b', i, b[i-1], b2[i]))
    print(f'alpha = {alpha}: {fn.split("/")[-1]}:', 'all 25 entries equal' if not bad else bad)

compare(F(1,4), R + 'methods_known/hairer1977_o6_s5_alpha1_4.txt')
compare(F(1,4), R + 'methods/s5_p6_exact_q14.txt')
compare(F(1,5), R + 'methods/s5_p6_exact_q15.txt')
compare(F(1,5), R + 'methods_known/hairer_wanner1976_o6_s5.txt')
compare(F(1,3), R + 'methods/s5_p6_exact_q13.txt')

# Theorem 14 condition (p. 291): 1/30 - (a2+a3+a4)/20 + (a2a3+a2a4+a3a4)/12 - a2a3a4/6 = 0
a2, a3, a4 = symbols('a2 a3 a4')
cond = Rational(1,30) - (a2+a3+a4)/20 + (a2*a3+a2*a4+a3*a4)/12 - a2*a3*a4/6
print('Theorem 14 at q12 nodes (1/2, 1/4, 3/4):', cond.subs({a2: Rational(1,2), a3: Rational(1,4), a4: Rational(3,4)}))
for (x, z) in [(Rational(1,3), Rational(3,5)), (Rational(1,3), Rational(5,7)), (Rational(1,3), Rational(4,5))]:
    e = cond.subs({a2: x, a4: z})
    print(f'(c2,c4) = ({x},{z}): condition in alpha_3:', factor(e), ' solutions:', solve(e, a3))
