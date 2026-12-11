"""[X] Battin 1976, Table 7 (p. 1017), typed from the 300-dpi page image; evaluated in exact arithmetic and
compared entry by entry with stored method files. Battin: stages k_0..k_4, nodes p_i, abar = c_ij,
y' weights b_i, y weights a_i = (1 - p_i) b_i, q_i = sum_j c_ij = p_i^2/2."""
from sympy import Rational as Q, symbols, integrate, prod, simplify
x = symbols('x')
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'rkn') + '/'

def battin(p1, p2, p3):
    p = [Q(0), p1, p2, p3, Q(1)]
    L6 = integrate(prod([x - pj for pj in p]), (x, 0, 1))
    b = [integrate(prod([(x - p[j]) / (p[i] - p[j]) for j in range(5) if j != i]), (x, 0, 1)) for i in range(5)]
    P = lambda i, j: p[i] - p[j]
    def H0(i, j, k):  # cyclic (1,2,3)
        return 1 / (12 * P(j, i) * P(k, i)) * (Q(1, 2) * p[j] * p[k] - Q(1, 5) * (p[j] + p[k]) + Q(1, 10))
    H1, H2, H3 = H0(1, 2, 3), H0(2, 3, 1), H0(3, 1, 2)
    c = {}
    c[(2, 1)] = 1 / (60 * (1 - p2) * P(3, 2)) * (Q(1, 2) * p3 - Q(1, 3)) / (p1 * b[2])
    c[(3, 1)] = 1 / (60 * (1 - p3)) * (1 / P(2, 1) * (Q(1, 2) * p1 - Q(1, 6)) - 1 / P(3, 2) * (Q(1, 2) * p2 - Q(1, 3))) / (p1 * b[3])
    c[(3, 2)] = 1 / (60 * (1 - p3) * P(1, 2)) * (Q(1, 2) * p1 - Q(1, 6)) / (p2 * b[3])
    c[(4, 1)] = (H1 - p1 * b[2] * c[(2, 1)] - p1 * b[3] * c[(3, 1)]) / (p1 * b[4])
    c[(4, 2)] = (H2 - p2 * b[3] * c[(3, 2)]) / (p2 * b[4])
    c[(4, 3)] = H3 / (p3 * b[4])
    for i in range(1, 5):
        c[(i, 0)] = p[i]**2 / 2 - sum(c.get((i, j), 0) for j in range(1, i))
    a = [(1 - p[i]) * b[i] for i in range(5)]
    return L6, p, c, b, a

def read(fn):
    A, cc, d, bb = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        f = line.split(); v = Q(f[-1])
        if f[0] == 'a': A[(int(f[1]), int(f[2]))] = v
        else: {'c': cc, 'd': d, 'b': bb}[f[0]][int(f[1])] = v
    return A, cc, d, bb

def compare(nodes, fn):
    L6, p, c, b, a = battin(*nodes)
    A2, c2, d2, b2 = read(fn)
    bad = []
    for i in range(1, 5):
        for j in range(0, i):
            if simplify(c[(i, j)] - A2.get((i + 1, j + 1), 0)) != 0: bad.append(('abar', i + 1, j + 1, c[(i, j)], A2.get((i + 1, j + 1))))
    for i in range(5):
        if p[i] != c2[i + 1]: bad.append(('c', i + 1))
        if simplify(b[i] - d2[i + 1]) != 0: bad.append(('d', i + 1, b[i], d2[i + 1]))
        if simplify(a[i] - b2[i + 1]) != 0: bad.append(('b', i + 1, a[i], b2[i + 1]))
    print(f'nodes {nodes}: L6 = {L6}; {fn.split("/")[-1]}:', 'all entries equal' if not bad else bad)

compare((Q(1, 4), Q(1, 2), Q(3, 4)), R + 'methods/s5_p6_exact_q14.txt')
compare((Q(1, 4), Q(1, 2), Q(3, 4)), R + 'methods_known/battin1976_o6_s5_table7_albrecht_nodes.txt')
compare((Q(1, 4), Q(1, 2), Q(3, 4)), R + 'methods_known/albrecht1955_o6_s5_eq2_1.txt')
compare((Q(1, 5), Q(1, 2), Q(4, 5)), R + 'methods/s5_p6_exact_q15.txt')
compare((Q(1, 2), Q(1, 4), Q(3, 4)), R + 'methods/s5_p6_exact_q12.txt')
compare((Q(1, 3), Q(1, 2), Q(2, 3)), R + 'methods/s5_p6_exact_q13.txt')
