"""Column lemma of order7/NOTES.md 4(e), checked symbolically on a generic 6-stage tableau (sympy), check A."""
import sympy as sp
n = 6
a = {(i, j): sp.Symbol(f'a{i}{j}') for i in range(1, n+1) for j in range(1, i)}
d = {i: sp.Symbol(f'd{i}') for i in range(1, n+1)}
c = {i: sp.Symbol(f'c{i}') for i in range(1, n+1)}
t = sp.Symbol('t')
p = [sp.expand(((1-t) - (1-t**(m+2))/(m+2))/(m+1)) for m in range(3)]
def rho(m, j):   # (d C^m A)_j - d_j p_m(c_j)
    return sum(d[i]*c[i]**m*a[(i, j)] for i in range(j+1, n+1)) - d[j]*p[m].subs(t, c[j])
x = sp.Symbol('x')
def elim(j, nodes, ms, unknowns):
    eqs = [sp.expand(rho(m, j).subs(nodes)) for m in ms]
    G = sp.groebner(eqs, *unknowns, d[j], c[j], x, order='lex')
    return [sp.factor(g) for g in G.exprs if not (set(g.free_symbols) & set(unknowns))]
# first form, j = 4, later stages 5, 6 both with node x
print("first form j=4:", elim(4, {c[5]: x, c[6]: x}, [0, 1], [a[(5, 4)], a[(6, 4)]]))
# first form, j = 5, only stage 6 (node x)
print("first form j=5:", elim(5, {c[6]: x}, [0, 1], [a[(6, 5)]]))
# second form, j = 4: stage 5 node x, stage 6 node 1
print("second form j=4:", elim(4, {c[5]: x, c[6]: 1}, [0, 1, 2], [a[(5, 4)], a[(6, 4)]]))
# second form, j = 3: stages 4, 5 node x, stage 6 node 1
print("second form j=3:", elim(3, {c[4]: x, c[5]: x, c[6]: 1}, [0, 1, 2], [a[(4, 3)], a[(5, 3)], a[(6, 3)]]))
# second form, j = 5: only stage 6 (node 1)
print("second form j=5:", elim(5, {c[6]: 1}, [0, 1, 2], [a[(6, 5)]]))
# variant not in the note: j = 3, stage 4 node 1 as well as stage 6 (two node-1 stages)
print("second form j=3, nodes (x,1,1):", elim(3, {c[4]: x, c[5]: 1, c[6]: 1}, [0, 1, 2], [a[(4, 3)], a[(5, 3)], a[(6, 3)]]))
# negative control: without rho_2 the second form gives nothing
print("j=4, (x,1), only rho0, rho1:", elim(4, {c[5]: x, c[6]: 1}, [0, 1], [a[(5, 4)], a[(6, 4)]]))
