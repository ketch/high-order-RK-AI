"""F_p-points of a zero-dimensional msolve input file (any variables) via msolve -P mod p; the sign convention of the
parametrization is fixed by checking all equations.  usage: python3 msp_points.py FILE p...   prints 'POINT p name=value ...'"""
import sys, subprocess, sympy as sp
src = open(sys.argv[1]).read().split('\n'); names = src[0].split(','); syms = sp.symbols(names)
eqs = [sp.Poly(sp.sympify(l.rstrip(',').replace('^', '**')), *syms) for l in src[2:] if l.strip()]
for p in map(int, sys.argv[2:]):
    fn = 'tmp/msp_%d.ms' % p; open(fn, 'w').write(src[0] + '\n%d\n' % p + '\n'.join(src[2:]))
    subprocess.run(['msolve', '-f', fn, '-P', '1', '-t', '1', '-o', fn + '.out'], check=True, capture_output=True)
    L = eval(open(fn + '.out').read().strip().rstrip(':'))
    if not (isinstance(L[1], list) and len(L[1]) > 5): print('p', p, 'no parametrization:', str(L)[:80]); continue
    par = L[1]; vars_ = par[3]; lin = par[4]; P = par[5][1]
    elim = P[0][1]; den = P[1][1]; nums = [n[0][1] for n in P[2]]
    ev = lambda co, x: sum(int(c) * pow(x, k, p) for k, c in enumerate(co)) % p
    li = [i for i, c in enumerate(lin) if c]; assert len(li) == 1 and lin[li[0]] == 1, lin
    others = [v for i, v in enumerate(vars_) if i != li[0]]
    n = 0
    for x in range(p):
        if ev(elim, x): continue
        d = ev(den, x)
        if d == 0: print('  root', x, 'den 0'); continue
        best = None
        for sg in (1, -1):
            val = {vars_[li[0]]: x}
            for nm, nn in zip(others, nums): val[nm] = sg * ev(nn, x) * pow(d, p - 2, p) % p
            if all(int(e.eval(tuple(val[n_] for n_ in names))) % p == 0 for e in eqs): best = val
        if best is None: print('  root', x, 'no sign fits'); continue
        n += 1; print('POINT', p, ' '.join('%s=%d' % (k, best[k]) for k in names), flush=True)
    print('p', p, 'eliminant degree', len(elim) - 1, 'F_p-points', n, flush=True)
