"""F_p-points of the system of a_family_any.py (chart 1): msolve -P mod p, roots of the eliminant in F_p, coordinates
(x_i = -n_i(x)/(c_i d(x)) style; the sign is fixed by checking the equations); prints tau, s and v0' = (1,w2,w3,w4,w5).
usage: python3 afany_points.py p..."""
import sys, subprocess, sympy as sp
src = open('tmp/afany_1_c0.ms').read().split('\n')
names = src[0].split(','); syms = sp.symbols(names)
eqs = [sp.sympify(l.rstrip(',').replace('^', '**')) for l in src[2:] if l.strip()]
for p in map(int, sys.argv[1:]):
    fn = 'tmp/afany_1_p%d.ms' % p; open(fn, 'w').write(src[0] + '\n%d\n' % p + '\n'.join(src[2:]))
    subprocess.run(['msolve', '-f', fn, '-P', '1', '-t', '1', '-o', fn + '.out'], check=True, capture_output=True)
    L = eval(open(fn + '.out').read().strip().rstrip(':'))
    if L[0] == -1 or L[1][0] == -1 or (isinstance(L[1], list) and len(L[1]) > 1 and L[1][1] == -1):
        print('p', p, 'no solution'); continue
    par = L[1]; vars_ = par[3]; lin = par[4]; P = par[5][1]
    elim = P[0][1]; den = P[1][1]; nums = [n[0][1] for n in P[2]]
    ev = lambda co, x: sum(int(c) * pow(x, k, p) for k, c in enumerate(co)) % p
    li = [i for i, c in enumerate(lin) if c]; assert len(li) == 1 and lin[li[0]] == 1, lin
    others = [v for i, v in enumerate(vars_) if i != li[0]]
    print('p', p, 'degree', len(elim) - 1, flush=True)
    for x in range(p):
        if ev(elim, x): continue
        d = ev(den, x)
        if d == 0: print('  root', x, 'den 0'); continue
        best = None
        for sg in (1, -1):
            val = {vars_[li[0]]: x}
            for nm, n in zip(others, nums): val[nm] = sg * ev(n, x) * pow(d, p - 2, p) % p
            if all(int(sp.Poly(e, *syms).eval(tuple(val[n_] for n_ in names))) % p == 0 for e in eqs): best = val
        if best is None: print('  root', x, 'no sign fits'); continue
        print('  POINT', p, 'tau', best['tau'], 's', best['s'], "v0'", 1, best['w2'], best['w3'], best['w4'], best['w5'])
