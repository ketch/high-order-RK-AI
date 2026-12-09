"""Checker b (extra): classical order 6, 7 stages, depth 6, started from saved linear-order-6 solutions
(file given) and from small random perturbations of them. Usage: python3 classical_from_linear.py sols.npy widths seed"""
import sys, time, numpy as np
from scipy.optimize import least_squares
fn, prof, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.argv = ['classical_search.py', '6', prof, '0', '0', '0']
import classical_search as cs
sols = np.load(fn); rng = np.random.default_rng(seed); t0 = time.time(); out = []; found = []
starts = [x for x in sols] + [x + rng.normal(scale=s, size=x.size) for x in sols for s in (0.05, 0.2) for _ in range(2)]
for x0 in starts:
    if time.time() - t0 > 45: break
    sol = least_squares(cs.res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    r = np.max(abs(cs.res(sol.x))); out.append((r, np.max(abs(sol.x))))
    if r < 1e-12: found.append(sol.x)
out.sort()
print(f"classical p=6 from linear solutions, profile {prof}: {len(out)} starts; best", " ".join(f"[{r:.1e},max|x|={g:.1e}]" for r, g in out[:4]))
np.save(f"classical_p6_{prof.replace(',', '_')}_from_linear.npy", np.array(found)); print(len(found), 'saved')
