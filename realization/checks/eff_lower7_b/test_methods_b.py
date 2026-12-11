"""Own residuals (beta-form and g-form, beta/g eliminated with pivot rows u o .) at stored numerical methods,
60 digits: (6,6) at p = 6, (7,8) at p = 7, (7,7)-linear at p = 7 (caterpillars), and the same with one
coefficient perturbed by 1e-3."""
import sys, glob, os
import mpmath as mp
from effb import residuals
mp.mp.dps = 60
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/methods")
def load(f):
    a, b = {}, {}
    for line in open(f):
        w = line.split()
        if not w or w[0].startswith("#"): continue
        if w[0] == "a": a[(int(w[1]), int(w[2]))] = mp.mpf(w[3])
        if w[0] == "b": b[int(w[1])] = mp.mpf(w[2])
    s = max(b)
    A = [[a.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    return A, [b[i + 1] for i in range(s)]
def maxres(out):
    return max(abs(r) for n in out for t, r in out[n])
if __name__ == "__main__":
  cases = [("s6_p6_eff_p6test_*.txt", 6, False), ("s8_p7_eff_*.txt", 7, False), ("s7_p7_eff_cat_*.txt", 7, True)]
  for pat, p, lin in cases:
      fs = sorted(glob.glob(os.path.join(D, pat)))[:4]
      for f in fs:
          A, b = load(f)
          row = [os.path.basename(f)]
          for form in ("beta", "g"):
              out, _, _ = residuals(A, b, p, form=form, lin=lin, one=mp.mpf(1), zero=mp.mpf(0), frac=lambda x: mp.mpf(x.numerator) / x.denominator)
              A2 = [r[:] for r in A]; A2[-1][1] += mp.mpf("1e-3")
              out2, _, _ = residuals(A2, b, p, form=form, lin=lin, one=mp.mpf(1), zero=mp.mpf(0), frac=lambda x: mp.mpf(x.numerator) / x.denominator)
              row.append(f"{form}: {mp.nstr(maxres(out), 3)} (perturbed {mp.nstr(maxres(out2), 3)}), #res {sum(len(v) for v in out.values())}")
          print(" | ".join(row), flush=True)
