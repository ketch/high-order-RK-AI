"""Checker A: stages that influence the result (b_i != 0, or a_ji != 0 for an influencing later stage j), threshold
1e-30 at 40 digits; and the zero-weight stages.  A method with an uninfluential stage could be shortened."""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep
mp.mp.dps = 40
eps = mp.mpf(10) ** -30
for path in sys.argv[1:]:
    A, b, _ = indep.read(path)
    s = len(b)
    need = [False] * s
    for i in range(s - 1, -1, -1):
        need[i] = abs(b[i]) > eps or any(need[j] and abs(A[j][i]) > eps for j in range(i + 1, s))
    zero = [i + 1 for i in range(s) if abs(b[i]) <= eps]
    print("%-40s s=%d influencing stages %d; zero weights at stages %s" % (os.path.basename(path), s, sum(need), zero))
