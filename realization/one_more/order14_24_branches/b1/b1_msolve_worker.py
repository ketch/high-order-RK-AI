"""b1_msolve_worker.py START STRIDE COUNT : for primes p_i < 2^30 (i = START, START+STRIDE, ...),
squarefree monic b-eliminant of the saturated branch-1 ideal
<W, D, E, D_Y(X), Delta, T c Y (Y-c) lc_Y(D) - 1, A - X - 3Y + 7c - 2b + 5T> modulo p:
msolve -P 1 (input coefficients reduced modulo p by mk_ms.py: msolve misreads integers above
2^63), coordinates recovered from the parametrization and checked on the input equation of A,
characteristic polynomial of b by resultants and interpolation, squarefree part.
Writes elim/m_<p>.txt: 'degree idealdegree' and the ascending coefficients."""
import sys, os, subprocess
import flint
import sympy as S
MS = os.path.expanduser('~/rk_msolve/inst/bin/msolve')
start, stride, count = map(int, sys.argv[1:4])
os.makedirs('elim', exist_ok=True)
primes = []; q = 2**30
while len(primes) < start + stride*count:
    q = int(S.prevprime(q)); primes.append(q)
for p in primes[start::stride][:count]:
    out = 'elim/m_%d.txt' % p
    if os.path.exists(out):
        continue
    ms = 'elim/in_%d.ms' % p
    with open(ms, 'w') as fh:
        subprocess.run([sys.executable, 'mk_ms.py', 'b1_polys_sat.txt', 'W,Ds,Es,Xr,V,Sat', 'T,X,Y,c,b', str(p), 'A'],
                       stdout=fh, check=True)
    subprocess.run([MS, '-t', '1', '-P', '1', '-f', ms, '-o', 'elim/out_%d' % p], capture_output=True, check=True)
    L = eval(open('elim/out_%d' % p).read().strip().rstrip(':'))
    os.remove(ms); os.remove('elim/out_%d' % p)
    if L[0] != 0:
        print(p, 'msolve: not zero-dimensional', flush=True); continue
    pp, nv, deg, names, lin = L[1][:5]
    P = L[1][5][1]
    e = flint.nmod_poly(P[0][1], p)
    pars = [flint.nmod_poly(q_[0][1], p) for q_ in P[2]]
    de = e.derivative(); g_, s_, t_ = flint.nmod_poly.xgcd(de, e)
    ok = None
    for xs in ([(-v) % e for v in pars], [v % e for v in pars],
               [(-v*s_*flint.nmod_poly([int(flint.nmod(1, p)/g_[0])], p)) % e for v in pars] if g_.degree() == 0 else []):
        if not xs:
            continue
        T, X, Y, c, b, A = xs[:6]
        if (A - X - 3*Y + 7*c - 2*b + 5*T) % e == 0:
            ok = xs; break
    if ok is None:
        print(p, 'coordinates not recovered', names, lin, flush=True); continue
    b = ok[4]
    n = e.degree()
    vals = [e.resultant(flint.nmod_poly([B], p) - b) for B in range(n + 1)]
    co = [flint.nmod(v, p) for v in vals]
    for j in range(1, n + 1):
        for i in range(n, j - 1, -1):
            co[i] = (co[i] - co[i - 1])/flint.nmod(j, p)
    cp = flint.nmod_poly([int(co[n])], p)
    for i in range(n - 1, -1, -1):
        cp = cp*flint.nmod_poly([-i, 1], p) + flint.nmod_poly([int(co[i])], p)
    sq = cp // cp.gcd(cp.derivative())
    sq = sq*flint.nmod_poly([int(flint.nmod(1, p)/sq[sq.degree()])], p)
    open(out, 'w').write('%d %d %d\n%s\n' % (sq.degree(), deg, n, ' '.join(str(int(sq[i])) for i in range(sq.degree() + 1))))
    print(p, 'ideal degree', deg, 'parametrization degree', n, 'squarefree b-eliminant degree', sq.degree(), flush=True)
