"""Numerical check [N] of the 'second scaling at X = 0' (12 branches over each of k = 5/3, 3/2): start from the
README's leading terms X = z^2 w, D = X d, k = k* (z = 1/c), solve the original equations by Newton, and measure
the orders in z of tau, k - k*, X, D; check that the 12 solutions per fibre are distinct."""
import sys, json
import mpmath as mp
import sympy as sp
from follow import model, newton, slope
import origin_quartic as oq

M = model(sys.argv[1] + '/iib_eqs.json')
ph = mp.expj(0.3)
zs = [ph * mp.mpf(10) ** -3, ph * mp.mpf(10) ** -4, ph * mp.mpf(10) ** -5]
for p, ks in [(4, sp.Rational(5, 3)), (5, sp.Rational(3, 2))]:
    o = oq.out[p]
    A6 = o['A'][6]
    seen = []
    for dd in mp.polyroots([mp.mpf(int(v)) for v in o['quartic'].all_coeffs()], maxsteps=300, extraprec=300):
        tt = complex(sp.N(o['t'].subs(sp.Symbol('d'), sp.Float(0)))) if False else None
        t0 = sp.lambdify(sp.Symbol('d'), o['t'], 'mpmath')(dd)
        H0 = sp.lambdify(sp.Symbol('d'), o['H'], 'mpmath')(dd)
        w3 = H0 / (-3003 * mp.mpf(A6.p) / A6.q)
        for j in range(3):
            w = mp.root(w3, 3) * mp.expj(2 * mp.pi * j / 3)
            kstar = mp.mpf(ks.p) / ks.q
            # first-order offset of k from row m (leading order X): (k - k*)/X -> kappa
            m = 9 - p; s0 = p + 9
            kk_, XX_ = sp.symbols('k X')
            am = oq.a[m]
            dXa = mp.mpf(sp.Rational(sp.diff(am, XX_).subs(XX_, 0).subs(kk_, ks)))
            dka = mp.mpf(sp.Rational(sp.diff(am.subs(XX_, 0), kk_).subs(kk_, ks)))
            Am1 = mp.mpf(sp.Rational(o['A'][m - 1])); A2 = mp.mpf(sp.Rational(o['A'][2]))
            off = (m - p) * (m - 6) * dXa + m * ((s0 - m - 1) * dd - (m + 1) * t0) * Am1 + (12 * dd * t0 * A2 if m == 4 else 0)
            kappa = -off / ((m - p) * (m - 6) * dka)
            start = lambda z: [kstar + kappa * z * z * w, z * z * w, z * z * w * dd]
            out = []
            for z in zs:
                x, r = newton(M, start(z), 1 / z)
                st = M.state(*x, 1 / z)
                tau = M.tau(st['f'], st['z'])
                out.append((z, x, tau, st))
            sl = lambda f: [round(float(slope(f(out[i]), f(out[i + 1]), out[i][0], out[i + 1][0])), 5) for i in range(2)]
            key = out[-1][1]
            distinct = all(max(abs(key[i] - y[i]) for i in range(3)) > mp.mpf(10) ** -30 for y in seen)
            seen.append(key)
            rec = dict(p=p, k=str(ks), kappa=complex(kappa), kappa_num=complex((key[0]-kstar)/key[1]), d=complex(dd), w=complex(w), tau=sl(lambda o: o[2]), kk=sl(lambda o: o[1][0] - kstar),
                       X=sl(lambda o: o[1][1]), D=sl(lambda o: o[1][2]), D_over_X=complex(key[2] / key[1]),
                       X_over_z2=complex(key[1] / out[-1][0] ** 2), s=complex(out[-1][3]['s']),
                       beta=complex(out[-1][3]['beta']), distinct=distinct)
            print(json.dumps(rec, default=str), flush=True)
    print('p', p, 'distinct branches', sum(1 for i, y in enumerate(seen) if all(max(abs(y[l] - seen[m][l]) for l in range(3)) > mp.mpf(10) ** -30 for m in range(i))))
