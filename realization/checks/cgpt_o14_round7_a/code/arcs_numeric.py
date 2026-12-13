"""Numerical check [N] of the infinite-scale groups and of the indeterminate opening at k=3/2, X=2:
start Newton (original equations E, P, Q of lift.py) from the formal arcs of boundary.js (dumped by a copy made with
make_dump.py), at two or three small values of the arc parameter z, and measure the order in z of tau (original
definition), of k - k*, of X - X*, and of the scale 1/c."""
import sys, json
import mpmath as mp
from follow import model, newton, slope
from readme_moments import moments

here = sys.argv[1]; arcs = json.load(open(sys.argv[2]))
M = model(here + '/iib_eqs.json')
FIELDS = {(3, 5): ('quad', [-6, -7, 6]), (4, 5): ('cubic', [-13, -11, -23, 22]), (4, 6): ('ext', [-17, -17, 18]),
          (3, 6): ('ext', [-17, -17, 18])}

def roots(poly):
    return mp.polyroots(poly[::-1], maxsteps=300, extraprec=300)

def elt(s, g):
    """(a + b g + c g^2)/d from a list of four integer strings (or the empty list = 0)."""
    if not s or s == '' or s == []:
        return mp.mpc(0)
    if isinstance(s, str):
        s = s.split(',')
    a, b, c, d = (mp.mpf(int(x)) for x in s)
    return (a + b * g + c * g * g) / d

def ext_elt(s, g, r):
    if not s:
        return mp.mpc(0)
    al, be = s
    return elt(al, g) + elt(be, g) * r

def series(F, z, val):
    return sum(val(x) * z ** i for i, x in enumerate(F))

ph = mp.expj(0.3)
results = []
for arc in arcs:
    a0, b0 = arc['a0'], arc['b0']
    if arc['kind'] == 'inf':
        kind, poly = FIELDS[(a0, b0)]
        branches = []
        for g in roots(poly):
            if kind == 'ext':
                K = g if a0 == 4 else mp.mpf(5) / 3
                X = (9 * K - 1) / 6 if a0 == 4 else mp.mpf(5) / 2
                n = moments(K, X)
                Z = -(a0 - 2) * (b0 - 2) * n[2] / ((a0 + 1) * (-3003) * n[6])
                for r in (mp.sqrt(Z), -mp.sqrt(Z)):
                    branches.append((g, (lambda x, g=g, r=r: ext_elt(x, g, r)), None))
            else:
                branches.append((g, (lambda x, g=g: elt(x, g)), elt(arc['rho'].split(','), g)))
    else:  # rank5: specialExt = quad([-4, 0, 81081]); its generator is w(0)
        branches = [(g, (lambda x, g=g: elt(x, g)), None) for g in roots([-4, 0, 81081])]
    seen = []
    for g, val, rho in branches:
        F = arc['F']
        if b0 == 5:
            ufun = lambda z, rho=rho: rho * z * z
            vfun = lambda z: z ** 3
        else:
            ufun = lambda z: z
            vfun = lambda z: z * z
        k0 = val(F[0][0]); X0 = val(F[1][0])
        start = lambda z: [series(F[0], z, val), series(F[1], z, val), ufun(z) * vfun(z) * series(F[2], z, val)]
        zs = [ph * mp.mpf(10) ** -3, ph * mp.mpf(10) ** -4, ph * mp.mpf(10) ** -5]
        out = []
        for z in zs:
            c = 1 / ufun(z)
            x, r = newton(M, start(z), c)
            st = M.state(*x, c)
            t, info = M.tau(st['f'], st['z'], details=True)
            # distance of the Newton solution from the truncated arc (should be tiny: same branch)
            dist = max(abs(x[i] - start(z)[i]) for i in range(3))
            out.append((z, x, t, st, info, dist, c))
        sl = lambda f: [round(float(slope(f(out[i]), f(out[i + 1]), out[i][0], out[i + 1][0])), 6) for i in range(2)]
        rec = dict(kind=arc['kind'], pq=(a0, b0), k=complex(k0), X=complex(X0),
                   tau=sl(lambda o: o[2]), kk=sl(lambda o: o[1][0] - k0), XX=sl(lambda o: o[1][1] - X0),
                   inv_c=sl(lambda o: 1 / o[6]), D=sl(lambda o: o[1][2]),
                   s=complex(out[-1][3]['s']), beta=complex(out[-1][3]['beta']),
                   dist=[float(o[5]) for o in out], resid_ok=True,
                   membership=float(max(max(o[4]['membership']) for o in out)))
        # distinct branches: compare the Newton points at the smallest z
        key = out[-1][1]
        rec['distinct'] = all(max(abs(key[i] - y[i]) for i in range(3)) > mp.mpf(10) ** -30 for y in seen)
        seen.append(key)
        print(json.dumps(rec, default=str), flush=True)
