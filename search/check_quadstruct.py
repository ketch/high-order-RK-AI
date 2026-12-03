"""Check quadstruct.py on Moenius's method: map four real embeddings of his 13-stage order-9 method into
the moenius13 design (with c_2 = 5/4, his value), rebuild the tableau from the parameters, and report
the order and D(1) residuals and the difference from the original tableau. Then the same for
embedding 10 in the calibrated design moenius13_fix34_bfreeTrue (c_3, c_4 fixed at his values, b free).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import quadstruct as Q  # noqa: E402
from remove_stage import load_moenius  # noqa: E402


def main():
    il = np.tril_indices(13, -1)
    for k in (10, 3, 0, 15):
        A, b = load_moenius(k)
        d = Q.moenius13(c2=A[1, 0])
        F, J, X, nord = Q.make(d)
        x = Q.from_tableau(d, A, b)
        r = np.asarray(F(x))
        y, y0 = np.asarray(X(x)), np.concatenate([A[il], b])
        print(f"embedding {k:2d}: max order res {np.abs(r[:nord]).max():.1e}  max D(1) res "
              f"{np.abs(r[nord:]).max():.1e}  max |rebuilt - original| {np.abs(y - y0).max():.1e}  "
              f"max |coef| {np.abs(y0).max():.1f}")
    A, b = load_moenius(10)
    d = Q.moenius13(c2=A[1, 0], fix34=True, bfree=True)
    F, J, X, nord = Q.make_fast(d)
    x = Q.from_tableau(d, A, b)
    r = F(x)
    y, y0 = np.asarray(X(x)), np.concatenate([A[il], b])
    print(f"embedding 10 in {d.name}: max order res {np.abs(r[:nord]).max():.1e}  max D(1) res "
          f"{np.abs(r[nord:]).max():.1e}  max |rebuilt - original| {np.abs(y - y0).max():.1e}")


if __name__ == "__main__":
    main()
