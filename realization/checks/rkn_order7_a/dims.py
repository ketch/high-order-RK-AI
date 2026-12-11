"""Dimension vectors d_l, dh_l and the Section 4 structures on known methods (check A)."""
import sys, mpmath as mp
from rknlin import *
base = '../../rkn/'
cases = [('methods_known/nystrom_o5_s4.txt', 5), ('methods/s4_p5_fulllm_11_38.txt', 5),
         ('methods/s5_p6_exact_q14.txt', 6), ('methods/s5_p6_exact_q12.txt', 6), ('methods/s5_p6_fulllm_23_0.txt', 6),
         ('methods_known/dep1987a_rkn64_6fm_o6_s6.txt', 6),
         ('methods_known/hairer1977_o7_s7_table6.txt', 7), ('methods/s7_p7_fulllm_81_5171.txt', 7),
         ('methods_known/hairer1977_o8_s8_table7.txt', 8), ('methods_known/dep1987b_rkn86_9fm_o8_s8_corrected.txt', 8)]
for f, p in cases:
    A, c, d, b = load(base + f); n = len(c)
    tol = mp.mpf('1e-15') if 'hairer1977_o7' in f else mp.mpf('1e-25')
    E, F, Eh, Fh, nu, rho, bhat = spaces(A, c, d, b)
    res = lin_residual(A, c, d, b, p)
    dl = [rank(F(l), n, tol)[0] for l in range(p)]
    dhl = [rank(Fh(k), n, tol)[0] for k in range(p)]
    El = [rank(E(l), n, tol)[0] for l in range(p)]
    print(f"{f}: n={n} p={p} lin-residual={mp.nstr(res,3)} START={abs(c[0])<tol} END={abs(c[n-1]-1)<tol and abs(b[n-1])<tol}")
    print("   d  =", dl, "  dh =", dhl, "  dim E_l =", El)
    print("   |bhat| =", mp.nstr(mp.norm(bhat), 3), "  |rho0| =", mp.nstr(mp.norm(rho(0)), 3), " |rho1| =", mp.nstr(mp.norm(rho(1)), 3), " |rho2| =", mp.nstr(mp.norm(rho(2)), 3))
