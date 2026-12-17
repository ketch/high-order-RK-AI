"""Read a msolve -P 1 output file: returns (vars, linear form, elim, den, [(num_i, c_i)]) with x_i = -num_i(x)/(c_i den(x)) (checked on a point)."""
def read(fn):
    s = open(fn).read().strip().rstrip(':').rstrip(';').replace('^', '**')
    L = eval(s)
    par = L[1]; vars_ = par[3]; lin = par[4]; P = par[5][1]
    return vars_, lin, P[0][1], P[1][1], [(n[0][1], n[1]) for n in P[2]]
def points_modp(fn, p):
    vars_, lin, elim, den, nums = read(fn)
    ev = lambda co, x: sum(int(c) * pow(x, k, p) for k, c in enumerate(co)) % p
    pts = []
    for x in range(p):
        if ev(elim, x): continue
        d = ev(den, x); assert d, 'den vanishes at a root mod p'
        pt = [(-ev(n, x) * pow(int(c) * d % p, p - 2, p)) % p for n, c in nums]
        pts.append(pt)
    return vars_, lin, pts
