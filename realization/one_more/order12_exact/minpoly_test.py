"""Test whether coordinates of a middle point (file from hp_middle.py, D digits) satisfy an integer polynomial of
degree <= NMAX with coefficients below 10^(D/(n+1) - 20) (LLL with flint).  A relation found at D digits is then
checked at the full precision of the file; 'none' means no such relation exists (up to the LLL approximation factor).
python3 minpoly_test.py POINTFILE NMAX [names]"""
import sys, flint, mpmath as mp
lines = [l.split() for l in open(sys.argv[1])]
D = len(lines[0][1].split('.')[1]); mp.mp.dps = D+10
V = {k: mp.mpf(v) for k, v in lines}
nmax = int(sys.argv[2]); names = sys.argv[3].split(',') if len(sys.argv) > 3 else ['d', 'v6', 'a', 'v10', 'v8']
for nm in names:
    x = V[nm]; res = None
    for n in range(1, nmax+1):
        use = D-30                                     # digits used in the lattice
        C = mp.mpf(10)**use
        rows = []
        for i in range(n+1):
            r = [0]*(n+2); r[i] = 1; r[n+1] = int(mp.nint(C*x**i)); rows.append(r)
        M = flint.fmpz_mat(rows).lll()
        v = [int(M[0, j]) for j in range(n+2)]
        coeffs = v[:n+1]
        bound = mp.mpf(10)**(use/(n+1)-20)
        if max(abs(c) for c in coeffs) < bound and any(coeffs):
            val = sum(c*x**i for i, c in enumerate(coeffs))
            if abs(val) < mp.mpf(10)**(-(D-20)+max(len(str(abs(c))) for c in coeffs)+5):
                res = (n, coeffs); break
    print(nm, 'relation of degree <= %d with small coefficients:' % nmax, res if res else 'none', flush=True)
