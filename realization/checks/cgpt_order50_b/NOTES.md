# Check B of `cgpt/order50/README.md`: 266 stages, classical order 50, rational coefficients

Date: 2026-12-14. Checker: an AI agent (check B), working independently of check A (`../cgpt_order50_a/` not read).
Not reviewed by a human specialist, not formalized. Verdict per claim: `CHECK.md`.

Labels: [P] proved by hand (here: a theorem of `realization/nonlinear/build/NOTES.md` applied after all its
hypotheses were checked), [X] exact computation over Q (or a nonzero residue of a p-integral rational computation,
which proves that the rational number is nonzero), [M] computation modulo a prime, [I] interval (ball) arithmetic,
[N] numerical, [Q] quoted.

Notation. s = 266 stages; A, b the tableau, c = A1 (row sums), C = diag(c). P_k = polynomials of degree <= k;
a functional on P_k is stored as its moment list (nu(t^0), ..., nu(t^k)). J = integration from 0. For a stage of the
construction: node x, degree k, moment row f, valuation bound v, and two combinations g, m of earlier *signed rows*
r_j. eta(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds with d = 23/25 and pi(t) = prod over the 20 marks (t - x).
"gen"/"norm": the two conventions for the free weights z_s of Theorem E at stages with rho_s = 0 (Section 4).

## 1. Results

1. **[P] The rational 266-stage tableau defined by the README's recipe has classical order exactly 50.** Lemma A
   (nonlinear form for the 124 predictor stages, linear form for the 128 correction stages), Lemma B and Theorem E
   (n = e = 24, g = 20, I = 5) of `realization/nonlinear/build/NOTES.md` apply; every hypothesis was checked [X]
   (Section 3), and 51 b.c^50 - 1 != 0 [X: nonzero residue modulo 2147483647, 2147483629, 2147483579].
2. **[I] The decimal file `search/solutions/s266_p50_rational_1.txt` (sha256 bcc88aad...) is within
   10^-410 max(1, |v|) of that rational tableau, entry by entry (all 35511 entries)**, by ball arithmetic at 6000 bits
   from my own assembly. Its largest entries are |a| = 1.3947e84 and |b| = 5.4904e86 [I], as stated.
   51 b.c^50 - 1 = 8.2458740031051307430e29 +- 4.4e9 [I] (README: (8.24587e29, 8.24588e29)).
3. **[M] Independent order test without trees** (own span-closure implementation, Section 5): modulo each of the
   three primes all rooted-tree conditions through order 50 hold, and with P = 51 the first failing order is 51.
4. **[N] Taylor test of the printed decimals** (own code, Section 6), three nonlinear systems with exp, reciprocals
   and products: scaled error <= 3.6e-159 for the coefficients of h^1..h^50, about 1e238..1e245 for h^51.
5. **Rational reconstruction from the decimals fails** after row 16 [X]: the exact entries of row 17 already have
   279-digit denominators, row 20 a 501-digit common denominator, row 27 about 1800 digits, and the predictor rows
   reach 35000 digits by stage 100. 410 digits determine a single rational only up to about 205-digit
   denominators (and a row-wise common denominator up to about 410 digits). Continued fractions recovered only
   rows 1-16 (plus zero entries). So the exact tableau was rebuilt from the recipe (own implementation).
6. **Zero-weight convention.** Theorem E sets z_s = 1 at the reflected stages with rho_s = 0. Applied to the
   correction system in the generalized form of Lemma A (zt = the z values of the stages, At zt = Ct zt), this is
   the tableau of the decimal file ("gen"). Applied to the normalized system (zt = 1) it gives a *different* rational
   tableau ("norm": 3200 entries differ from the file, in rows 139-141 and in rows from 147 on) which also has order exactly 50
   ([P] by the same argument, [M] by span closure modulo the three primes). Both are correct; any nonzero z_s works
   where rho_s = 0 (Section 4). The README and the notes do not say which form is meant; reproducing the file needs
   "gen".
7. The exact tableau as explicit rationals was not written out: assembling it over Q is slow (heights above; my
   exact run was stopped after 19 minutes inside the predictor). The exact object is specified compactly by the
   stage data (`data/predictor.json.gz`, 6.9 MB; `data/correction.json.gz`, 0.8 MB) together with
   `code/verify_gen.py` (assembly per Lemma A / Theorem E); `code/engine.py` regenerates the data in about 4.5 minutes.

## 2. Route

1. `code/reconstruct.py`: continued-fraction reconstruction of every decimal with tolerance 10^-410 max(1,|v|);
   a fit counts as credible if q^2 * 2 tol < 10^-20. Result: `logs/reconstruct.log`.
2. `code/engine.py`: my own implementation of the recipe (written from the README and from reading, not running or
   importing, `cgpt/order50/*.py`), with the seeds 3 and 29 and the seed files `dense5.json`, `initial.json` read as
   data. It writes, for each stage, (x, k, f, v, g, m). Nothing in the proof depends on this program: the data are
   checked as untrusted input. It matters only for identity with the decimal file, which item 2 of Section 1 settles.
   Spaces are fitted in the lexicographically first basis of the qualifying moment rows; this is canonical, so the
   recipe's caches do not change the choices. Agreement: the five evaluation abscissae (978, 693, 22, 987, 379)/997,
   the 20 pool nodes, all 266 nodes (row sums of the decimal file, `code/rowsums.py`) and every entry (item 2).
3. `code/verify.py` (exact Q) and `code/verify_gen.py` (the same construction modulo a prime, or in ball arithmetic):
   checks of the data and assembly of the tableau from the statements of Lemma A, Lemma B and Theorem E; I did not use
   cgpt's `tableau.py`. Structural supports (the set of indices where a vector can be nonzero) decide exact zeros.
4. `code/spanclose.py`: span-closure order test modulo a prime (Section 5).
5. `code/taylor.py`: Taylor test of the printed decimals (Section 6).
6. Controls: `code/negative_data.py`, the order-8 method `realization/nonlinear/build/methods/order8_s11.txt`, perturbed
   tableaux (Section 7). `code/claims.py`, `code/chaincheck.py`: exact checks of the README's side statements and of
   the terminal chain. `code/heights.py`, `code/probe_heights.py`: exact heights.

## 3. Hypotheses checked

Predictor (124 stages, nonlinear form of Lemma A), correction (128 stages, linear form), `logs/verify_mod_*.log`,
`logs/claims.log`, `logs/chaincheck.log`:

- [X] For every stage i >= 1 (k >= 1, len f = k+1): sum_j g_j f_j = nu(J .) on P_{k-1} and sum_j m_j f_j =
  nu((t-x) .) on P_{k-1}, over Q; all rows used are earlier and have degree >= k-1; the rows in m have recorded
  valuation >= v, and v = min(k+1, those valuations), 0 < v <= k+1, and (predictor) 2v >= k+1. By induction every
  recorded v is a lower bound for the valuations on the support of the signed row, so (R3) holds for m' at order k.
- [X] Lemma A needs c_j != x on the support of m'. At every stage, no index in the structural support of the
  m-combination has the node x (this covers the repeated seed abscissa 34/19).
- [X] z = nu(1) + m.1 != 0 at every stage: nonzero residue modulo each of three primes, with every division in the
  modular computation by a unit (so the residue is the reduction of the rational z).
- [X] Row sums: c = A1 equals the designed node at every one of the 266 stages (mod p and [I]).
- Lemma B [X]: the rows of degree >= 23 span P_23^* (rank 24); the selected 24x24 moment matrix (selection as in the
  recipe) is inverted exactly over Q. Dense order 11 after 33 rows (rank 11 on P_10), and before stage 115 the rows
  with valuation >= 12 have ranks 21 and 15 on P_22, P_23, as the README says.
- Marks [X]: exactly the stages 0, 119..123 (zero-based) have v >= 25; nodes 0 and (978, 693, 22, 987, 379)/997.
  With the 14 new evaluations at the other pool nodes there are 20 distinct nodes x_1 = 0, ..., x_20; I = 25 - 20 = 5.
- Admissibility at e = 24 [X]: rows of degree >= 24 of the correction have rank 22 after 125 rows and 25 after 128.
- H1, H2 [X]: rho is the signed row of correction stage 125 (one-based); f_125 = eta on P_25 (eta computed twice,
  two ways); stages 121..125 have degree 25 and m-combination (previous row, weight 1), and the moment rows of
  120..124 are eta prod(t - x_u) on their full range; stage 120 has degree 24. With Lemma A this gives
  r_i (C - x_i) = r_{i-1}, so rho C^j is in the span of r_125, ..., r_{125-j}: order 25 = e+1 for j <= 4, order
  >= 24 = e for j = 5, with the functionals eta(t^j .). After scaling (At, Ct) -> (d At, d Ct) the functional eta
  becomes psi(f) = int_0^1 pi(1-s) f(s) ds. This is H1 (i <= 5) and H2 (i <= 4).
- H3 [X]: pi(1 - d c_s) = 0 (exact over Q) exactly for the correction stages 2, 113-118, 126-128 (one-based); rho is
  structurally zero exactly there (stages 126-128 are after rho; the others are outside its support); at all other
  stages rho_s has a nonzero residue modulo each prime.
- Explicitness [X]: every assembled row is zero on and above the diagonal.

## 4. Lemmas A, B and Theorem E as used here

I re-derived the three statements from `realization/nonlinear/build/NOTES.md`, Sections 1 and 3.

- **Lemma A** [P], nonlinear and linear forms: correct as stated and as used. The stage row is (g + mA)/z with
  m = m'(C - x)^{-1}; the signed row r = z delta_s - m has functional nu and order k; v_s >= min(k+1, v on supp m').
  The data supply g and -m' as combinations of earlier signed rows; the conditions needed (orders of the rows
  combined, (R3) for m' at order k, c_j != x on supp m', z != 0) are those checked in Section 3. The recipe's signed
  rows R and generalized rows a (scaled by z) are the same objects in the coordinates z_j k_j; my code uses k.
- **Lemma B** [P]: correct. The rows B_d are combinations of signed rows of degree >= 23, hence k-rows of order 23
  (Lemma 0), and Y = y0 + sum_d t^{d+1}/(d+1) B_d k has degree <= 24 (remark 1 of `../nonlinear/CHECK.md`, needed by
  Theorem E, holds). Adding the Lagrange terms l_a(t)(U_a - Y(x_a)) at the marks (degree <= 19, each term O(h^25))
  keeps dense order 24 and the degree bound, and makes Y(x_a) = U_a at all 20 nodes (checked).
- **Theorem E** with I = 5 > 0 [P]: the earlier check read this case but tested only I = 0. I re-derived the two
  places where I enters. (a) The bracket <pi Q> - b2 Q(X2) rho with deg Q_m <= I-1+a, a = m-n-1 <= e+1: needs
  rho (1-Ct)^i zt = int pi(t) t^i for i <= I+e, which follows from rho Ct^I of order e (H1). (b) The term xi: needs
  rho (1-Ct)^i At u zt for |u| <= e-a; powers Ct^j with j <= I-1 use H2 (word length <= e+1), powers j >= I split off
  Ct^I and use H1 (word length <= (a-1) + 1 + (e-a) = e). Both are correct.
  **Where rho_s = 0 the value of z_s does not matter**: with X2_s a node of pi, F(X2_s) = F_pi(X2_s), so
  G_s = z_s(k_s - Y'(X2_s) - F_pi(X2_s)) = M(X2_s) w_s (the z_s cancel against w_s/z_s in U_s), and G = P + rho Q(X2)
  holds for any nonzero z_s. Theorem E fixes z_s = 1, but "1" depends on the form of the linear system: if
  zt != 1 (generalized form, At zt = Ct zt) and the system is normalized to zt = 1, the construction is unchanged at
  stages with rho_s != 0 (z_s scales with zt_s) but the choice z_s = 1 at rho_s = 0 corresponds to z_s = zt_s in the
  normalized form. The decimal file uses z_s = 1 in the generalized form. Not an error; an unstated convention.
- The tableau assembled here follows Theorem E's construction literally: second part s = 1..128 in reversed order,
  A2 = (d At)^T reversed, X2 = 1 - d Ct reversed, b2 = zt reversed, U_s = Y(X2_s) + w_s/z_s,
  G_s = z_s(k_s - Y'(X2_s) - F_pi(X2_s)), w = y(J F_pi) + A2 G, y1 = Y(1) + <F_pi> + b2 G, with
  y(q)_s = sum_{d<=24} <(1-t)^d q> (Bt_d)_s and Bt_d the rows of order 24 for the coefficient of t^d (the unique
  combination of the lexicographically first basis of rows of degree >= 24, as in the recipe, divided by d^d).

## 5. Span-closure test

`code/spanclose.py`, written from the description in `realization/checks/tools/spancheck/NOTES.md`, Section 1 (the
lemma and theorem there were read; no code of spancheck or of Zhang was used). Joint vectors (u(t), e(t) x^{gr t}) in
F_p^{s} + F_p[x]_{<P}; extension (A v, I f), product (v o w, f h); the functional b.v - int_0^1 f vanishes on all
retained candidates of grade <= P-1 iff all trees of order <= P satisfy their conditions over F_p (p > P). The
candidates of one grade are processed in one batch (extensions and products of a grade-g candidate have grade
>= g+1, so the order within a grade does not matter). On the 266-stage tableau: 22483 candidates, 314 retained,
6 s, 127 MB per prime.

The modular tableaux are the reductions of the rational tableau (Section 3), so these are [M] statements about the
rational tableau. They do not use Lemmas A, B or Theorem E.

## 6. Taylor test

`code/taylor.py`: y' = f(y) in R^3 with f1 = c0 + c1 y2 y3 + 1/(1 + c2 y1 + c3 y3), f2 = c4 exp(c5 y1 + c6 y2) +
c7 y1 y3, f3 = c8/(1 + c9 y2) + c10 y1 y2 y3 + c11 exp(c12 y3), random small rational c (seeds 1, 2, 3), y0 = 0.
The exact Taylor coefficients of y(h) are computed over Q; those of one step of the printed tableau in ball
arithmetic (4096 bits) by power-series recurrences through h^51. Scaled error |method - exact| / max(1, |exact|):
seed 1: 3.6e-159 (m <= 50), 3.5e245 (m = 51); seed 2: 4.9e-165, 3.1e238; seed 3: 3.1e-162, 2.0e245. This is one
random combination of the conditions of each order per system, so [N] evidence.

## 7. Controls

- `logs/negative_data.log`: five mutations of the stage data (a g weight, an m weight, a valuation bound raised by
  one, a moment of a correction stage, a node moved onto a node in the m-support) are all rejected by the exact data
  check. (The last one is rejected by the m-identity, not by the repeated-abscissa test itself.)
- Span closure: the 11-stage order-8 method `realization/nonlinear/build/methods/order8_s11.txt` passes P = 8 and
  fails at order 9 (`logs/span_control_order8_P*.log`); the 266-stage tableau with a(200,100) += 1, a(200,1) -= 1
  (row sum kept) fails at order 3 (`logs/span_2147483629_P50perturb.log`).
- Taylor test: the same perturbation of the decimal tableau fails at h^3 (`logs/taylor_1_perturbed.log`).
- Decimal comparison: the "norm" tableau, a different correct tableau, is detected as different from the file
  (`logs/verify_arb6000_norm.log`), so the comparison can fail.

## 8. Reproduction

Python 3.12 with python-flint 0.9.0, numpy (venv on the workstation). From a folder containing `code/`, the decimal
file, and `dense5.json`, `initial.json` copied from `cgpt/order50/` (data only), with `PYTHONPATH=code`:

    python3 code/engine.py predictor.json correction.json .            # 4.3 min, 0.3 GB
    python3 code/verify_gen.py predictor.json correction.json mod 2147483647 tab_mod_2147483647.txt   # 16 s, 81 MB
    python3 code/verify_gen.py predictor.json correction.json arb 6000 s266_p50_rational_1.txt         # 26 s, 128 MB
    python3 code/spanclose.py tab_mod_2147483647.txt 50 2147483647     # 6 s; with 51: first failure at order 51
    python3 code/taylor.py s266_p50_rational_1.txt 1                    # 14 s, 165 MB
    python3 code/chaincheck.py predictor.json correction.json; python3 code/claims.py predictor.json correction.json
    python3 code/negative_data.py predictor.json correction.json
    python3 code/reconstruct.py s266_p50_rational_1.txt recon.json     # 2.9 min
    python3 code/heights.py predictor.json 40; python3 code/rowsums.py predictor.json correction.json s266_p50_rational_1.txt

Append `norm` to the `verify_gen.py` commands for the other convention. `code/verify.py` does the whole assembly
over Q; it is correct in principle but slow (stopped after 19 min, 0.26 GB, still in the predictor;
`logs/verify_exactQ_stopped.log`; `logs/probe_heights.log`: 100 predictor stages take 348 s and reach 35168-digit
entries). Its data checks (`check_data`) are what `verify_gen.py` imports.

## 9. Open

- The explicit rational entries were not written out (Section 1, item 7).
- The order test over Q without the theory (span closure over Q) is out of reach at these heights; it was done
  modulo three primes only.
- The README's replay (`cgpt/order50/run.sh`) was not run (rule: no cgpt code is run).
