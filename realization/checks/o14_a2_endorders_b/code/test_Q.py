"""Transcription test of the quartic cut Q (round3.md): for random rational a_0..a_4 (a_4 != 0) and moments
m_0..m_3 with m_4 chosen so that sum a_i m_i = 0, Res_{4,3}(F, L) = a_4^5 det M, where F(x) = sum a_i x^i and
L(G) = sum_{j=1..4} m_{j-1} sum_{i=j+1..5} f_i G^{i-j-1}  (f_i = a_{i-1}; interior/end_checks/README.md,
'A cubic in the double node ...').  Also a negative control: perturbing d breaks the identity."""
import random
from fractions import Fraction as Fr
import flint
from cuts import sylvester, Q_cut

Q = flint.fmpq


class RQ:
    @staticmethod
    def zero(): return Q(0)
    @staticmethod
    def one(): return Q(1)
    @staticmethod
    def sc(x, q): return x * Q(q.numerator, q.denominator)


random.seed(7)
ok = 0
for trial in range(20):
    a = [Q(random.randint(-9, 9), random.randint(1, 4)) for _ in range(5)]
    if a[4] == 0:
        a[4] = Q(3)
    m = [Q(random.randint(-9, 9), random.randint(1, 4)) for _ in range(4)]
    m.append(-(sum(a[i] * m[i] for i in range(4))) / a[4])
    # Q_cut takes f (a_0..a_4) and the moment dict S with m_i = S_{i+3}/((i+2)(i+3))
    S = {i + 3: m[i] * (i + 2) * (i + 3) for i in range(5)}
    S.update({1: Q(0), 2: Q(0)})
    detM = Q_cut(a, S, RQ)
    f = [None] + a  # f_i = a_{i-1}, i = 1..5
    L = [Q(0)] * 4
    for j in range(1, 5):
        for i in range(j + 1, 6):
            L[i - j - 1] += m[j - 1] * f[i]
    res = flint.fmpq_mat(sylvester(a, L, 4, 3, RQ)).det()
    if res == a[4] ** 5 * detM or res == -a[4] ** 5 * detM:
        ok += 1
print('identity Res_{4,3}(F,L) = +-a4^5 det M holds in', ok, 'of 20 random trials')
# negative control: drop the a_4 factor in the corner entries (m3 instead of a4 m3): identity must fail
bad = 0
for trial in range(5):
    a = [Q(random.randint(-9, 9), random.randint(1, 4)) for _ in range(4)] + [Q(3)]
    m = [Q(random.randint(-9, 9), random.randint(1, 4)) for _ in range(4)]
    m.append(-(sum(a[i] * m[i] for i in range(4))) / a[4])
    S = {i + 3: m[i] * (i + 2) * (i + 3) for i in range(5)}; S.update({1: Q(0), 2: Q(0)})
    a_bad = a[:4] + [Q(1)]
    detM_bad = Q_cut(a_bad, S, RQ)
    f = [None] + a
    L = [Q(0)] * 4
    for j in range(1, 5):
        for i in range(j + 1, 6):
            L[i - j - 1] += m[j - 1] * f[i]
    res = flint.fmpq_mat(sylvester(a, L, 4, 3, RQ)).det()
    if res != a[4] ** 5 * detM_bad and res != -a[4] ** 5 * detM_bad:
        bad += 1
print('negative control (a_4 replaced by 1 inside M): identity fails in', bad, 'of 5 trials')
