# Classical order 23 with 68 explicit Runge–Kutta stages

The method gives the real nonlinear bound \(47\le s_{\min}(23)\le68\). The lower bound is the existing caterpillar result. The previous order-23 construction in Section 6 of `realization/nonlinear/build/NOTES.md` uses 71 stages and was tested in a prime field.

The stage count is \(32+4+32\). The first 32 stages give dense order eleven and include four usable interpolation nodes counting the origin. Four further evaluations complete the eight nodes for the endpoint correction. The adjoint contributes the last 32 stages.

## The dense order-eleven predictor

Start with the 26-stage Stepanov–Zhang dense order-ten block from `realization/moderate/explicit2/build20.py`, with free evaluation nodes \(1/6,73/210,2/3\) and auxiliary nodes \(2,3,4\). Use the same block as the starting point for the adjoint. Denote its unscaled abscissae by \(c_i\), numbered from one. Set \(a=2/3\), \(d=1/5\). In physical time the eight distinct marks are
\[
  0,\quad 1-dc_i\ (2\le i\le6),\quad 1/3,\quad 2/3 .
\]
Work in unscaled predictor time and let \(y_j=(1-dc_{j+2})/a\) for \(j=0,1,2\). Write \(E_j f=f(y_j)\), \(H_j f=\int_0^{y_j} f(t)\,dt\), and \(Jf(t)=\int_0^t f(u)\,du\).

For order eleven there is a nonlinear constraint on the rows used to generate new stages. In Lemma A of the endpoint construction, a degree-ten row requires a multiplication predecessor supported where the stage error has valuation at least six. For the initial block, stage 1 is exact and stages 13 onward meet this threshold. Stages 2 through 12 are excluded from the multiplication predecessor. The integration predecessor is free to use the whole block.

Append three degree-ten rows at nodes 6, 7 and 8. At the step indexed by \(k=2,1,0\) respectively, take a functional \(L_k\) in
\[
 \operatorname{span}(H_0,\ldots,H_k,E_0,\ldots,E_{k-1})
\]
whose chosen representation has nonzero coefficient on \(H_k\). To construct it at node \(x=8-k\), let \(U\subseteq\mathcal P_9\) be the common kernel of the functionals realized by degree-nine rows vanishing at stages 2 through 12. Impose \(L_k((t-x)u)=0\) for all \(u\in U\). Then its multiplication predecessor admits a row with the required support. The integration predecessor exists because all degree-nine functionals are available without the support restriction. The program fixes \(L_k\) by row reduction and checks solvability and the nonzero coefficient on \(H_k\).

Now append evaluations of order eleven in the forward order \(y_0,y_1,y_2\). The row for \(H_0\) is already available. Once \(E_0\) is present, the row for \(L_1\) gives \(H_1\); once \(E_1\) is present, the row for \(L_2\) gives \(H_2\). These six new stages bring the count to 32 and complete the coefficient rows for dense order eleven. The four remaining nonzero marks can therefore be evaluated directly. After scaling by \(a\) this gives the 36-stage predictor with eight marks.

## The endpoint

Apply Theorem E in `realization/nonlinear/build/NOTES.md` with \(n=11\), \(e=10\), and \(I=4\). The number of marks is \(n+1-I=8\), and the endpoint order is \(n+e+2=23\).

Use the adjoint construction in `cgpt/order22_60/README.md` with the new monic degree-eight node polynomial \(\pi\). Its functional is
\[
 \psi(f)=d^{-1}\int_0^1 \pi(1-s)f(s/d)\,ds .
\]
Starting from the 23-stage prefix, five degree-ten rows at 6 through 10 prepare the last four degree-eleven rows at 11 through 14. The two changes of basis within equal-abscissa pairs preserve word identities. The construction checks that the transformed endpoint row vanishes precisely at stages 2 through 6, exactly those with \(\pi(1-dc_i)=0\).

## Exact certificate

The coefficient field is \(\mathbb Q(\sqrt3,\alpha)\), where \(\alpha=\sqrt{(7+2\sqrt7)/21}\). The predictor test enumerates all 3,047 rooted trees through order eleven and checks its dense coefficients and marked evaluations. The adjoint certificate checks the required word identities over the same field by propagating homogeneous word spaces. Theorem E then certifies the full nonlinear order. The linear-chain condition at order 24 distinguishes exact order 23 from higher order.

The decimal tableau is `s68-p23.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), with 150 significant digits. The regenerated exact archive uses one-based keys `a i j` and `b i`. Values are lists of rational coefficients in ascending powers of \(\sqrt3+\alpha\). Missing entries are zero. From the repository root, reproduce the construction and test the exported exact tableau at two split primes with

```sh
cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o /tmp/rk-field.so
PYTHONINTMAXSTRDIGITS=0 RK21_FIELD=/tmp/rk-field.so python3 -B cgpt/order23/construct.py
PYTHONINTMAXSTRDIGITS=0 python3 -B cgpt/order23/check_tableau.py 0
PYTHONINTMAXSTRDIGITS=0 python3 -B cgpt/order23/check_tableau.py 1
```
