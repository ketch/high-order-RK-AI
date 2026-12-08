"""Near-solutions of search16.py: longer iteration, parameters, singular values. python3 diag16.py nstarts seed"""
from search16 import *
ns, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed); Us = seedU(4, 7); q = Us[3][0].copy(); U0 = np.array(Us[6]); lob = lobatto(9); C = list(combinations(range(7), 3)); n = 13; lo = np.full(n, -8.0); hi = np.full(n, 8.0); lo[0] = .15; hi[0] = 1.3; lo[1] = -.5; hi[1] = 1.5; R = []
for t in range(ns):
    ix = C[rng.integers(len(C))]; m = lob[list(ix)]; v = np.concatenate([[rng.uniform(.3, 1.2), rng.uniform(.02, 1.0)], rng.uniform(-.1, 1.6, 4), rng.uniform(-.3, 1.4, 3), rng.normal(size=3), [rng.uniform(-.3, 1.5)]])
    try: v, f = lm16(v, lo, hi, q, U0, m, 1500)
    except (np.linalg.LinAlgError, ZeroDivisionError): continue
    R.append((f, ix, v))
R.sort(key=lambda r: r[0])
for f, ix, v in R[:14]:
    m = lob[list(ix)]; r = res16(v, q, U0, m); Jm = np.array([(res16(v + 1e-6 * np.eye(n)[k], q, U0, m) - res16(v - 1e-6 * np.eye(n)[k], q, U0, m)) / 2e-6 for k in range(n)]).T; s = np.linalg.svd(Jm)[1]
    print("%.1e" % f, ix, "d,w", v[:2].round(4).tolist(), "x", v[2:6].round(4).tolist(), "s", v[6:9].round(4).tolist(), "h,g", v[9:12].round(4).tolist(), "s5 %.4f" % v[12], "\n     1-d*x", (1 - v[0] * v[2:6]).round(4).tolist(), "res", ' '.join('%.0e' % x for x in r), "sv", ' '.join('%.0e' % x for x in s))
