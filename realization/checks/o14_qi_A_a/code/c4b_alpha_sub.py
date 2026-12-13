"""Alpha subcase (N5 Sec. 3): theta N_7 = (g-1) N_7 + c9 N_9 on V_5 (r_9(C-c9) = g r_7).
Solve for (k or d, z, g, c9). Expect only II with 6k^2-15k+10 = 0, c9 = k (= c_7)."""
import sympy as sp
k, d, z, g, c9 = sp.symbols('k d z g c9')
a = k**3*(6*k**2 - 15*k + 10)
for nm, F, par in [('I', lambda j: j + (d if j == 1 else 0), d), ('II', lambda j: k**j - a, k)]:
    N9 = lambda j: z if j == 1 else j*F(j - 1)
    eqs = [sp.expand(j*F(j) - (g - 1)*F(j) - c9*N9(j)) for j in range(1, 6)]
    guard = par*(par - 1) if nm == 'II' else par
    w = sp.symbols('w')
    GB = sp.groebner(eqs + [w*guard - 1], w, z, g, c9, par, order='lex')
    print(nm, 'Groebner basis (guard', guard, '!= 0):')
    for e in GB.exprs:
        if not e.has(w):
            print('   ', sp.factor(e))
