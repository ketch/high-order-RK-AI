import numpy as np
from search_rkn import make_fun
for lin in (False, True):
    fun, jacf, P, idx, conds = make_fun(6, 5, lin)
    x = np.random.default_rng(1).normal(0, .5, P)
    J = jacf(x); h = 1e-6
    Jfd = np.array([(fun(x + h*e) - fun(x - h*e)) / (2*h) for e in np.eye(P)]).T
    print('lin', lin, 'max jac error', np.max(np.abs(J - Jfd)), 'scale', np.max(np.abs(J)))
