"""Independent elimination of the Gb scale with python-flint (no SymPy in the exact steps).

Rows (normalized variable, coefficients on t^1..t^7, entries in Q[k]): g = J^2 q, t g, J g, (d m) J q, (d m) q,
with d m = d t^2 - S t + P (p = P/d, s = S/d, from the rank condition; see sp_derive.py), and
Kc = K(ct)/c = t - 27 c t^2 + ... + 429 c^6 t^7.  rank <= 5 of these six rows is necessary (all lie in U_7(12),
dimension 5).  The 6x6 minors E_j (column j omitted) are expanded along the Kc row.

Writes logs to stdout; writes R (coefficients) to R66.txt.
"""
import itertools, time, sys
from flint import fmpq_poly, fmpq, fmpz_poly, fmpz, fmpz_mpoly_ctx, nmod_poly
T0 = time.perf_counter()
x = fmpq_poly([0, 1])                                   # the variable k
KCO = [1, -27, 225, -825, 1485, -1287, 429]             # K/t
d = 36*x**4 - 432*x**3 + 801*x**2 - 315*x + 31
P = -2*x*(306*x**3 - 669*x**2 + 361*x - 39)
S = ((11682*x**3 - 135441*x**2 + 206868*x + 24123)*P + (198594*x**3 - 353550*x**2 + 123619*x + 105261)*d) / 83669
assert all(c.denom() == 1 for c in S.coeffs())
assert d.gcd(P) == 1
cub = 18*x**3 - 39*x**2 + 25*x - 3


def tmul(f, g):                                          # product of coefficient lists (index = power of t)
    out = [fmpq_poly(0)] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] = out[i + j] + a * b
    return out


def J(f):
    return [fmpq_poly(0)] + [a / (i + 1) for i, a in enumerate(f)]


def T(f):
    return [fmpq_poly(0)] + list(f)


def pad(f, n):
    assert len(f) <= n and all(a == 0 for a in f[n:])
    return list(f) + [fmpq_poly(0)] * (n - len(f))


q = tmul(tmul([fmpq_poly(0), fmpq_poly(1)], [fmpq_poly(-1), fmpq_poly(1)]),
         tmul([fmpq_poly(fmpq(-1, 2)), fmpq_poly(1)], [-x, fmpq_poly(1)]))
g = J(J(q))
dm = [P, -S, d]
rows = [pad(r, 8)[1:8] for r in (g, T(g), J(g), tmul(dm, J(q)), tmul(dm, q))]
assert all(pad(r, 8)[0] == 0 for r in (g, T(g), J(g), tmul(dm, J(q)), tmul(dm, q)))


def det(M):
    """determinant by Laplace expansion along the first row (small sizes only)"""
    n = len(M)
    if n == 1:
        return M[0][0]
    out = fmpq_poly(0)
    for j in range(n):
        if M[0][j] == 0:
            continue
        sub = [r[:j] + r[j + 1:] for r in M[1:]]
        out = out + (-1) ** j * M[0][j] * det(sub)
    return out


# 5x5 minors of the 5x7 matrix
m5 = {}
for cols in itertools.combinations(range(7), 5):
    m5[cols] = det([[r[j] for j in cols] for r in rows])
gm = fmpq_poly(0)
for v in m5.values():
    gm = gm.gcd(v)
print('gcd of the 5x5 minors of the five rows (rank 5 except at its roots):', gm)

ctx = fmpz_mpoly_ctx.get(('k', 'c'), 'lex')
kk, cc = ctx.gens()


E = []
for j in range(7):                                       # omit column j of the 7 columns t^1..t^7
    cols = [i for i in range(7) if i != j]
    # 6x6 matrix: rows + Kc; expand along the Kc row (last row): sign (-1)^(5 + pos)
    terms = []
    for pos, i in enumerate(cols):
        rest = tuple(cc for cc in cols if cc != i)
        mi = m5[rest]
        if mi == 0:
            continue
        terms.append(((-1) ** (5 + pos), i, mi))
    # common denominator
    L = 1
    for _, _, mi in terms:
        L = L * mi.denom() // fmpz(L).gcd(mi.denom())
    Ej = ctx.from_dict({})
    for sg, i, mi in terms:
        num = mi * L
        assert all(cf.denom() == 1 for cf in num.coeffs())
        poly_k = sum((fmpz(int(cf)) * kk ** e for e, cf in enumerate(num.coeffs()) if cf != 0), ctx.from_dict({}))
        Ej = Ej + sg * KCO[i] * cc ** i * poly_k      # Kc coefficient at t^(i+1) is KCO[i] c^i
    if not Ej.is_zero():
        E.append(Ej)
print('number of nonzero E_j:', len(E), ' degrees in (k, c):', [e.degrees() for e in E])

# eliminate c
res = []
for e in E[1:]:
    r = E[0].resultant(e, 'c')
    if not r.is_zero():
        res.append(r)
G = res[0]
for r in res[1:]:
    G = G.gcd(r)
print('number of nonzero resultants Res_c(E_0, E_j):', len(res))
# to a univariate fmpz_poly in k
dct = G.to_dict()
deg = max(m[0] for m in dct)
assert all(m[1] == 0 for m in dct)
Gk = fmpz_poly([dct.get((i, 0), 0) for i in range(deg + 1)])
fac = Gk.factor()
print('gcd of resultants: degree', Gk.degree(), ' factorization (degree, multiplicity):',
      [(f.degree(), e) for f, e in fac[1]], ' content', fac[0])
small = [f for f, e in fac[1] if f.degree() < 66]
print('small factors:', [str(f) for f in small])
Rl = [f for f, e in fac[1] if f.degree() == 66]
assert len(Rl) == 1
R = Rl[0]
Pz = fmpz_poly([int(cf * P.denom()) for cf in P.coeffs()])
for f in small:
    assert Pz % f == 0, 'small factor does not divide P'
print('R irreducible over Q (FLINT factor gives a single factor of degree 66 with multiplicity 1); leading coeff',
      R.coeffs()[-1], ' max coefficient bits', max(abs(int(a)).bit_length() for a in R.coeffs()))
with open(sys.argv[1] if len(sys.argv) > 1 else 'R66.txt', 'w') as fh:
    fh.write('\n'.join(str(int(a)) for a in R.coeffs()) + '\n')
# a second irreducibility check: R is irreducible modulo some prime? (sufficient if degree is kept)
for pr in [1000003, 1000033, 1000037, 1000039, 1000081, 1000099, 1000117, 1000121, 1000133, 1000151]:
    Rp = nmod_poly([int(a) % pr for a in R.coeffs()], pr)
    fp = Rp.factor()
    print('R mod', pr, ': degrees of irreducible factors', sorted(f.degree() for f, e in fp[1]))
print('elapsed', round(time.perf_counter() - T0, 2))
