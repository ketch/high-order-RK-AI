"""Identification of R(w,Y) with the moving Y-polynomial at one node (w0 = 2) modulo a prime.

The eight central forms at w0 in the chart f1 = g1 = 1, with u f5 g5 = 1 (removes the ten constant sections,
which have an outer coefficient zero) and Yv h(g) - yg(g) = 0, are solved by msolve modulo p (coefficients
reduced mod p before writing; no parentheses).  The minimal polynomial of Yv on the solution set (computed from
msolve's rational parametrization) is compared with R(w0, Y) mod p.  Equality, squarefreeness and coprimality
with the constant factor give the identification used in NOTES.md, Section 2.
usage: fibre_check.py polys.pkl msolve_binary workdir
"""
import sys, subprocess, re, pickle
import flint
from forms import central_forms_int
import puiseux as PU

p = 999983
w0 = 2
polys, msolve, wd = sys.argv[1], sys.argv[2], sys.argv[3]
C = central_forms_int()
names = ['f2', 'f3', 'f4', 'f5', 'g2', 'g3', 'g4', 'g5', 'u', 'Yv']
fv = ['1', 'f2', 'f3', 'f4', 'f5']
gv = ['1', 'g2', 'g3', 'g4', 'g5']
eqs = []
for k in range(8):
    terms = {}
    for i in range(5):
        for j in range(5):
            c = sum(C[k][i][j][e] * w0**e for e in range(len(C[k][i][j]))) % p
            if c:
                mono = '*'.join(x for x in (fv[i], gv[j]) if x != '1') or '1'
                terms[mono] = (terms.get(mono, 0) + c) % p
    eqs.append('+'.join(f'{c}*{m}' if m != '1' else f'{c}' for m, c in terms.items() if c))
eqs.append(f'u*f5*g5+{p - 1}')
h, yg = PU.h, PU.yg
t = []
for j in range(5):
    if h[j] % p:
        t.append(f'{h[j] % p}*Yv' + (f'*{gv[j]}' if j else ''))
    if yg[j] % p:
        t.append(f'{(-yg[j]) % p}' + (f'*{gv[j]}' if j else ''))
eqs.append('+'.join(t))
txt = ','.join(names) + '\n' + str(p) + '\n' + ',\n'.join(eqs) + '\n'
assert '(' not in txt and ')' not in txt
open(f'{wd}/fibre_w2.ms', 'w').write(txt)
subprocess.run([msolve, '-f', f'{wd}/fibre_w2.ms', '-o', f'{wd}/fibre_w2.out', '-P', '1'], check=True)
out = open(f'{wd}/fibre_w2.out').read()
print('msolve output head:', out[:200].replace('\n', ' '))
# parse [0, [char, nvars, deg, vars, linear form, [elim, den, [params]]]]
nums = re.findall(r'-?\d+', out)
# robust approach: evaluate with Python by parsing the nested list
data = eval(out.strip().rstrip(':'))
info = data[1]
char, nv, deg, varnames, lin, rest = info[0], info[1], info[2], info[3], info[4], info[5]
print('degree of the solution set:', deg, ' linear form:', lin)
F = flint.nmod_poly
assert lin == [0] * (len(varnames) - 1) + [1], 'separating form is not Yv'
elim = F([c % p for c in rest[1][0][1]], p)   # eliminating polynomial in the separating element Yv
assert elim.degree() == deg
res = elim * pow(int(elim.coeffs()[-1]), -1, p)
# R(w0, Y) mod p
D = [flint.fmpq_poly(c) for c in pickle.load(open(polys, 'rb'))['det']]
R, info2 = PU.residual(D)
Rw = [int(c(w0)) % p for c in R]
Rm = F(Rw, p)
Rm = Rm * pow(int(Rm.coeffs()[-1]), -1, p)
print('deg R(2,Y) mod p:', Rm.degree(), ' deg moving Y-polynomial:', res.degree())
print('moving Y-polynomial == R(2,Y) mod p (monic):', res == Rm)
print('squarefree:', Rm.gcd(Rm.derivative()).degree() == 0)
from fractions import Fraction as Fr
ok = True
for key, (lam, e) in info2['const_mult'].items():
    l = Fr(lam)
    val = int(Rm(l.numerator * pow(l.denominator, -1, p) % p))
    ok &= val != 0
print('R(2, lambda_c) != 0 mod p for all ten constant values:', ok)
