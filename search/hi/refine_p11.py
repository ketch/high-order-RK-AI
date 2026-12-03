"""Gauss-Newton refinement (float64, minimum-norm steps) of an order-11 candidate on the full tableau
x = (strict lower A, b), with rkjit TriJac residuals/Jacobian. Prints max|res| per step, the singular
values of J near zero (dimension of the local solution set), and writes FILE.refined if improved.
Usage: python hi/refine_p11.py FILE [steps]"""
import sys
import numpy as np
sys.path.insert(0, ".")
from rkjit import TriJac

fn = sys.argv[1]; steps = int(sys.argv[2]) if len(sys.argv) > 2 else 6
x = np.loadtxt(fn, comments="#")
s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
tj = TriJac(s, 11)
r, J = tj(x)
hist = [np.max(np.abs(r))]
for k in range(steps):
    dx = np.linalg.lstsq(J, -r, rcond=1e-12)[0]
    x = x + dx
    r, J = tj(x)
    hist.append(np.max(np.abs(r)))
    if hist[-1] < 1e-15:
        break
sv = np.linalg.svd(J, compute_uv=False)
print(fn.split("/")[-1], "s", s, "max|res| per step", " ".join(f"{h:.2e}" for h in hist))
print("  J:", J.shape, "rank (sv > 1e-8 sv_max)", int(np.sum(sv > 1e-8 * sv[0])), "of", J.shape[1],
      " smallest sv", " ".join(f"{v:.1e}" for v in sv[-6:]), " sv_max", f"{sv[0]:.2e}")
if hist[-1] < hist[0]:
    np.savetxt(fn + ".refined", x, fmt="%.17e")
