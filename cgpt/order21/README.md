# An explicit 58-stage Runge–Kutta method of order 21

There is a real algebraic 58-stage explicit Runge–Kutta method of classical order exactly 21. The project’s caterpillar lower bound at this order is 42. The previous order-21 counts located in the project were 61 in the general construction and 60 in an adapted construction tested over a prime field. The comparison is with constructions located in the search, without a claim of optimality.

## Construction

Use the endpoint correction theorem (Theorem E in `realization/nonlinear/build/NOTES.md`) with dense order \(n=10\), adjoint degree \(e=9\), and \(I=0\). The theorem requires eleven interpolation nodes and gives endpoint order \(10+9+2=21\).

Use the 26-stage Stepanov–Zhang dense block in `realization/moderate/explicit2/build20.py` with three evaluation nodes \((1/6,73/210,2/3)\) and auxiliary abscissae \((2,3,4)\). Scale the predictor by \(a=2/3\). Its existing evaluations at scaled abscissae \(a\{0,1,1/6,73/210,2/3\}\) supply five interpolation nodes. A second, unscaled copy of the dense block supplies a linear adjoint realization \((A,C,\mathbf1)\). Write its abscissae as \(c_i\), numbered from 1. Set \(d=1/5\). Add the six predictor evaluations at
\[
  1-dc_2,\quad 1-dc_3,\quad 1-dc_4,\quad 1-dc_5,\quad 1-dc_6,\quad 3/8.
\]
These are eleven distinct nodes in total. Let \(\pi\) be their monic node polynomial. In the unscaled adjoint choose an order-nine row \(r\) realizing the functional
\[
   f\longmapsto d^{-1}\int_0^1\pi(1-t)f(t/d)\,dt .
\]
Thus \(d r\) realizes the required endpoint functional after scaling the adjoint by \(d\).

The support of the adjoint row determines whether this choice of nodes works. In the untransformed adjoint the row vanishes at stages 7 and 8 as well as 2 through 6. Stages 7 and 13 have the same abscissa, as do stages 8 and 14. Set
\[
 T=I+e_{13}e_7^T+e_{14}e_8^T .
\]
Replace \((A,C,\mathbf1)\) by \((TAT^{-1},C,T\mathbf1)\), and right-multiply each output row, including \(r\), by \(T^{-1}\). Since \(TC=CT\), every word identity survives this change. Unit lower triangularity preserves strict explicitness of the adjoint. The transformed entries at 7 and 8 acquire contributions from 13 and 14. The exact check gives
\[
 (rT^{-1})_i=0\quad\Longleftrightarrow\quad i\in\{2,3,4,5,6\}
 \quad\Longleftrightarrow\quad \pi(1-dc_i)=0 .
\]
This verifies the support hypothesis H3. The degree-nine word tests below verify H1 and admissibility. H2 has an empty index range. The endpoint construction now uses \(26+6+26=58\) derivative evaluations.

## Exact certificate

All computations take place in \(K=\mathbb Q(\sqrt3,\alpha)\) with \(\alpha=\sqrt{(7+2\sqrt7)/21}\). For the primitive element \(\theta=\sqrt3+\alpha\) the defining polynomial is
\[
441\theta^8-5880\theta^6+25816\theta^4-42784\theta^2+21904=0 .
\]
The exact run checks all 1,205 rooted trees of orders 1 through 10 for the dense predictor and its marks. For each of the 1,023 words in two letters of length at most nine, it checks the endpoint functional and all ten coefficient rows of the transformed adjoint. It also checks the support hypothesis, the final row sums, and strict lower triangularity. Theorem E then gives the full nonlinear order. Direct computation over \(K\) gives \(22!b^TA^{21}\mathbf1\ne1\), establishing failure at order 22.

The file `s58-p21-exact.json.gz` contains a sparse JSON object. Keys have the form `a i j` or `b i` with one-based indices. Each value lists rational coefficients in ascending powers of \(\theta\), starting with the constant coefficient. Omitted entries are zero. The corresponding 150-significant-digit tableau is `s58-p21.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md). The maximum difference between the exact and decimal entries, scaled by the larger of one and the exact entry's magnitude, is below \(4.5\times10^{-150}\).

From the repository root, with FLINT 3 and the Python dependencies of the existing dense-block generator installed, run

```sh
cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o /tmp/rk21-field.so
RK21_FIELD=/tmp/rk21-field.so python3 -B cgpt/order21/construct.py
python3 -B cgpt/order21/check_tableau.py
python3 realization/moderate/explicit2/series_test.py cgpt/order21/s58-p21.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 58 21
```

The second Python command checks the saved exact tableau directly by generating homogeneous forest spans in a prime field. The final command checks the decimal tableau on three independent nonlinear series examples.
