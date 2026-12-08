# Classical order 21 with 56 explicit Runge–Kutta stages

There exists a 56-stage explicit Runge–Kutta method of order exactly 21 over the reals. This improves the 58-stage construction in `cgpt/order21`. The known caterpillar lower bound is 42.

| Construction | Dense predictor | Extra marked evaluations | Reflected adjoint | Total |
|---|---:|---:|---:|---:|
| Previous | 26 | 6 | 26 | 58 |
| Here | 26 | 4 | 26 | 56 |

## Construction

Apply Theorem E in `realization/nonlinear/build/NOTES.md` with dense order \(n=10\), adjoint degree \(e=9\), and \(I=2\). This gives order \(n+e+2=21\) with \(n+1-I=9\) marks. Number stages from one, take \(a=2/3\) and \(d=1/5\), and write \(c_i\) for the unscaled adjoint abscissae. The marks are
\[
   0,\quad a,\quad 1-dc_i\ (2\le i\le 6),\quad 2/13,\quad 4/13 .
\]
Choose the three free evaluation nodes of the Stepanov–Zhang predictor to be \((1-dc_i)/a\) for \(i=2,3,4\). After scaling by \(a\), the 26-stage predictor therefore supplies the first five marks, including the origin. Append an order-ten evaluation at each of the four remaining marks.

For the adjoint, retain only the first 20 stages of the dense block. Let \(\pi\) be the monic polynomial with the nine marks as roots and define
\[
 \psi_2(f)=d^{-1}\int_0^1\pi(1-s)f(s/d)\,ds,\quad
 \psi_1(f)=\psi_2((t-11)f),\quad
 \psi_0(f)=\psi_1((t-10)f).
\]
Write \(F_i=\psi_i J\) for \(i=1,2\), where \(J\) is integration from zero. Four degree-nine rows at nodes 6, 7, 8 and 9 prepare the two degree-ten rows at 10 and 11. The construction of the first two rows accounts for the missing functionals at degree eight.

Specifically, let \(U\subseteq\mathcal P_8\) consist of the polynomials killed by every available degree-eight row functional. A candidate degree-nine functional \(L\) at node \(x\) must annihilate both \(JU\) and \((t-x)U\) to admit the two predecessor rows. At node 6 choose such a functional \(G\) in the span of evaluations at integers 12 through 21. This takes \(\dim U\) from two to one. At node 7 choose a functional in \(\operatorname{span}(\psi_0,F_1,F_2)\) satisfying the two remaining predecessor restrictions. This takes \(\dim U\) to zero. The script fixes both choices by row reduction. At nodes 8 and 9 use \(F_1\) and \(\psi_0+G+F_1+F_2\), respectively. The resulting rows realize \(\psi_0,F_1,F_2\) at degree nine.

Choose a degree-nine row \(r_0\) for \(\psi_0\). The last two stages realize \(\psi_1,\psi_2\) on degree-ten words with rows satisfying
\[
 r_1(C-10I)=r_0,\qquad r_2(C-11I)=r_1 .
\]
These identities give the endpoint row \(r_2\) the two additional moment conditions. The exact certificate checks every required word for \(r_2,r_2C,r_2C^2\) and every degree-nine coefficient row.

Finally conjugate the adjoint by \(T=I+e_{13}e_7^T+e_{14}e_8^T\) and transform the input and output rows accordingly. Each pair has equal nodes, so \(T\) commutes with \(C\). The transformed endpoint row vanishes exactly at stages 2 through 6, whose reflected nodes are precisely the adjoint nodes among the marks. This proves the support hypothesis of Theorem E.

## Exact tableau and checks

The coefficients belong to \(\mathbb Q(\sqrt3,\alpha)\), where \(\alpha=\sqrt{(7+2\sqrt7)/21}\). The compressed JSON uses one-based keys `a i j` and `b i`; a value gives rational coefficients in ascending powers of \(\sqrt3+\alpha\). Missing entries are zero. The text file gives the tableau to 150 significant digits.

The characteristic-zero certificate checks all 1,205 rooted trees through order ten on the predictor and all adjoint conditions in Theorem E. It checks explicitness and \(22!b^TA^{21}\mathbf1\ne1\) on the joined tableau. A second program reads the saved coefficients, specializes at a split prime, and checks all rooted-tree conditions using homogeneous forest spans.

To reproduce from the repository root, run

```sh
cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o /tmp/rk-field.so
RK21_FIELD=/tmp/rk-field.so python3 -B cgpt/order21_56/construct.py
python3 -B cgpt/order21_56/check_tableau.py
```
