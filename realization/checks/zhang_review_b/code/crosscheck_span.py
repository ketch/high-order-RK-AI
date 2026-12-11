"""Cross-check of spancheck.py against brute-force enumeration of all rooted trees (exact rationals):
(1) first failing order, (2) dimension of the joint span (stage vector, exact polynomial) at each grade."""
import sys, random
from fractions import Fraction
sys.path.insert(0, __import__('os').path.dirname(__file__))
from rkcore import read_tableau, trees
from spancheck import check, FieldQ

def brute(A, b, p):
    s = len(A)
    T, by = trees(p)
    Phi, APhi = [], []
    first_fail = None
    vecs_by_grade = {}
    for k, (ch, n, g) in enumerate(T):
        if not ch:
            v = [Fraction(1)] * s
        else:
            v = APhi[ch[0]][:]
            for c in ch[1:]:
                v = [x * y for x, y in zip(v, APhi[c])]
        Phi.append(v)
        APhi.append([sum(A[i][j] * v[j] for j in range(s)) for i in range(s)])
        if first_fail is None and sum(x * y for x, y in zip(b, v)) != Fraction(1, g):
            first_fail = n
        # joint vector: stage vector and polynomial (|t|/gamma) x^(|t|-1)
        poly = [Fraction(0)] * p
        poly[n - 1] = Fraction(n, g)
        vecs_by_grade.setdefault(n - 1, []).append(v + poly)
    dims, rows = [], []
    for gr in range(p):
        rows += vecs_by_grade.get(gr, [])
        dims.append(rank(rows))
    return first_fail, dims

def rank(rows):
    M = [r[:] for r in rows]
    rk, col, ncol = 0, 0, len(M[0]) if M else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][col] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][col] != 0:
                f = M[i][col] / M[rk][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk

def closure(A, b, p):
    r = check(A, b, p, FieldQ())
    r2 = check(A, b, p, FieldQ(), test=False)
    dims = [sum(1 for g in r2['grades'] if g <= gr) for gr in range(p)]
    return r['fail_order'], dims

cases = []
for f, p in [('controls/rk4.txt', 6), ('controls/rk4_perturbed.txt', 6), ('methods/midpoint_extrap/s3_p3_midpoint_extrap.txt', 6),
             ('methods/midpoint_extrap/s5_p4_midpoint_extrap.txt', 7), ('methods/midpoint_extrap/s7_p5_midpoint_extrap.txt', 8), ('methods/midpoint_extrap/s10_p6_midpoint_extrap.txt', 8)]:
    s, A, b = read_tableau(f)
    cases.append((f, A, b, p))
random.seed(1)
for t in range(6):
    s = random.choice([3, 4, 5])
    A = [[Fraction(random.randint(-5, 5), random.randint(1, 4)) if (j < i or (t % 2 and j == i)) else Fraction(0)
          for j in range(s)] for i in range(s)]
    b = [Fraction(random.randint(-5, 5), random.randint(1, 4)) for _ in range(s)]
    cases.append(('random %s s=%d' % ('DIRK' if t % 2 else 'ERK', s), A, b, 7))
# planted: mpx_p7 with b changed in a direction that keeps orders <= 2
s, A, b = read_tableau('methods/midpoint_extrap/s13_p7_midpoint_extrap.txt')
b2 = b[:]; b2[3] += Fraction(1, 7); b2[4] -= Fraction(1, 7)
cases.append(('mpx_p7 with b_4 += 1/7, b_5 -= 1/7', A, b2, 8))
allok = True
for name, A, b, p in cases:
    bf, bd = brute(A, b, p)
    cf, cd = closure(A, b, p)
    ok = (bf == cf) and (bd == cd)
    allok &= ok
    print('%-40s brute: first fail %s, joint dims %s | closure: first fail %s, dims %s  %s' % (name, bf, bd, cf, cd, 'AGREE' if ok else 'DISAGREE'))
print('all agree:', allok)
