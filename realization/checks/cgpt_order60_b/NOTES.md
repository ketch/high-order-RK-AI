# Check B of `cgpt/order60/README.md`: 348 stages, classical order 60, rational coefficients

Date: 2026-12-14. Checker: an AI agent (check B). I did not read `realization/checks/cgpt_order50_a/` or
`realization/checks/cgpt_order60_a/`. I read `cgpt/order60/*` and `cgpt/order50/{moments,tableau}.py` but did not run
or import them. Not reviewed by a human specialist, and not formalized. Verdicts per claim are in `CHECK.md`. The method
is the same as in `../cgpt_order50_b/NOTES.md`.

Labels:
- [P]: a theorem of `realization/nonlinear/build/NOTES.md`, applied after all its hypotheses were checked.
- [X]: exact. This means either computed over Q, or a statement derived from a computation modulo a prime that is
  rigorous over Q: a nonzero residue, or a nonsingular matrix, from a computation in which every division was by a unit.
- [M]: modulo a prime. [I]: ball arithmetic. [N]: numerical. [Q]: quoted.

Notation:
- P_k: the polynomials of degree <= k. A functional on P_k is stored as its moments.
- Stage data: node x, degree k, moment row f, valuation bound v, and the combinations g (integration) and m
  (multiplication) of earlier signed rows.
- n = e = 29, I = 7, d = 23/25, g = 23 marks; pi(t) = prod over the marks (t - x).
- eta(t^j) = d^{-j} int_0^1 pi(1-s) s^j ds, psi_7 = eta, psi_{i-1} = psi_i((t - x_i) .).
- "gen" is the zero-weight convention of Theorem E that the file uses: z_s = 1 in the generalized form of the linear
  system, where rho_s = 0 (see `../cgpt_order50_b/NOTES.md`, Section 4).

## 1. Results

1. **[P] The rational 348-stage tableau defined by the recipe has classical order exactly 60.**
   - Lemma A (nonlinear form for the 166 predictor stages, linear form for the 167 correction stages), Lemma B, and
     Theorem E with n = e = 29, g = 23, I = 7 apply.
   - Every hypothesis was checked (Section 3).
   - 61 b.c^60 - 1 != 0 [X]: nonzero residue modulo 2147483647, 2147483629, 2147483579 and 1000000007.
2. **[I] Every one of the 60726 decimals** of `search/solutions/s348_p60_rational_1.txt` (sha256 97064f9c...) is within
   1e-650 max(1,|v|) of this rational tableau. This is ball arithmetic at 8192 bits from my own assembly.
   - Largest |a| = 5.2835424e131 and largest |b| = 2.4596531e123.
   - 61 b.c^60 - 1 = -235500660411473681324571.0 +- 0.03.
   - All three agree with the README.
3. **[M] Span-closure test** (own code, no trees enumerated).
   - Modulo each of the three primes 2147483647, 2147483629 and 2147483579, all rooted-tree conditions hold through
     order 60: 37926 candidates, rank 406 (= 348 + 60 - 2), 6 s each.
   - With P = 61 the first failing order is 61.
4. **[N] Taylor test of the printed decimals** through h^61, on three 3-dimensional nonlinear systems with exp,
   reciprocals and products.
   - Scaled error through h^60: 3.1e-180, 3.2e-186 and 8.7e-180.
   - Scaled error at h^61: about 1e318.
5. **The preparation certificate is valid over Q** [P, X].
   - A preparation is defined by exact trial functionals and three pivot choices, made modulo 1000000007:
     - the independent rows (the "ids" of the basis);
     - the pivot columns D;
     - the trial columns D'.
   - Given these choices, the weights solve linear systems with the square matrices L_D and C_D'.
   - If both matrices are nonsingular over Q, both predecessor identities hold over Q by construction. Reason: on the
     columns D the weights reproduce the targets, and on the complementary columns all residuals vanish because C a = 0.
   - A rational matrix with p-integral entries whose reduction modulo p is nonsingular is nonsingular over Q. The
     reduction is the residue computed by the same formulas, provided every earlier division was by a unit modulo p.
   - So the recipe's argument (inverses checked modulo 1000000007) is valid.
   - My replay confirms it independently:
     - all 18 preparations (4 lower, 7 upper, 7 + 1 correction) replay modulo 1000000007, the three other primes, and
       in 8192-bit balls;
     - every square matrix is invertible in each ring;
     - every residual equation holds there;
     - all predecessor identities hold.
6. **[X] Data identical to the recipe's.** All nodes, all 23 pool nodes, the terminal zeros, the bush value and every
   decimal agree with the README and the file.
7. **Exact rational entries were not written out.** Exact arithmetic for the preparations is impractical, because the
   heights grow quickly:
   - one 14x14 lower preparation took 30 s;
   - my exact workstation build did not finish the 28x28 upper preparations within an hour (Section 8).
   - The exact object is specified by the stage data plus the pivot choices (`data60.json`, 11.8 MB, 5.2 MB gzipped).
     `code/build60.py` regenerates it in 22 s, so it is not stored here.

## 2. Route

1. `code/build60.py` runs the recipe with my own code:
   - `engine.py` and `engine60.Grid` for the layers and extensions, exact over Q;
   - `rrealizer.py` and `ringla.py` for the preparations;
   - seeds 3, 31 and 29; `cgpt/order60/open6.json` and `cgpt/order50/initial.json` are read as data.
   - Layers, extensions, evaluation stages and chain stages have exact moment rows.
   - Each preparation is stored as its exact trial functionals T and its choices (ids, D, D'), chosen modulo 1000000007
     as the recipe does.
   - The g-combinations of evaluation and chain stages are stored as the recipe's triangular substitution.
   - Laptop: 22 s, 0.2 GB; two runs gave byte-identical output.
2. `code/verify60.py` takes a ring argument: modulo a prime, or balls. It:
   - checks every identity of the exact stages over Q;
   - replays every preparation, evaluation and chain stage in the ring and checks all identities there;
   - assembles the tableau from the statements of Lemma A, Lemma B and Theorem E (not from cgpt's `tableau.py`);
   - writes the tableau modulo p, or compares every decimal in ball arithmetic.
   - Exact zeros are decided by structural support. A combination's support is the union of the supports of its rows,
     whatever the weights; an index outside it is an exact zero over Q. This matters for repeated abscissae and for H3.
3. `code/spanclose.py` is the same span-closure code as for order 50.
4. `code/taylor.py`: the same as for order 50, with order and precision as parameters (DEG = 61, 6144 bits).
5. `code/claims60.py`: ranks and counts of the README. `code/negative60.py`: mutations of the data.

## 3. Hypotheses checked

Logs: `logs/verify60_*.log` and `logs/claims60.log`.

**Lower predictor** (49 stages: 15 seed rows, 9 layers, 4 preparations, 4 evaluations; vmin = 7):
- 40 stages exact over Q [X], the other 8 in four primes [M].
- Each preparation's identities hold over Q by item 5 of Section 1.
- The evaluations' g-combinations equal the triangular substitution of the recipe. Their identities hold in every ring,
  and over Q as a consequence of the preparation identities.
- Valuation bounds: every row used in an m-combination has v >= v_i, with 2v_i >= k+1.
- Nodes outside the structural support: no repeated-abscissa conflict.
- z != 0 at every stage (nonzero residue).
- Dense order 14 (Lemma B): the rows of degree >= 13 have full rank 14 on P_13. This is full rank modulo a prime, hence
  over Q, and the 14x14 inverse exists in every ring.
- Marks: 0 and 1/31..4/31 with v = 15 (evaluation stages of degree 14).

**Bridge** [P]. The upper system starts from 49 rows on the same nodes:
- the origin;
- the four lower evaluation stages: delta rows with functional p -> p(x) on P_14, valuation 15. By Lemma 0 they are good
  rows of order 14.
- 14 "slots" with the lower dense rows B_0..B_13 as physical rows. These are k-rows of order 13 (Lemma B) with
  functional "coefficient of t^d". Their recorded valuation is 0, so they can only enter g-combinations of stages of
  degree <= 14. The check rejects them in any m-combination (negative control 5).
- the remaining 30 indices, which are never used (checked).
- Lemma A accepts any k-row of order k-1 as g, so this is a legitimate use. It is Theorem 1 of the notes in practice:
  the new generation integrates with the dense output and multiplies only by rows with valuation >= 15, and
  2 * 15 >= k + 1 for all k <= 29.

**Upper predictor** (stages 49..165: 6 layers, extension, 7 preparations, 7 evaluations; vmin = 15):
- 103 stages exact over Q, the rest replayed.
- Every stage has v >= 15.
- Dense order 29: the rows of degree >= 28 have rank 29 on P_28 (full modulo a prime).
- Marks with v >= 30: 0 and 1/37..7/37 (evaluation stages of degree 29).
- 15 further pool nodes are evaluated as Y(x). Pool: 0, k/37, 1 - d*3/55 = 1306/1375, 1 - d*8/113 = 2641/2825, and
  (2i+1)/83 for i = 1..13.

**Correction** (linear form; 167 stages):
- The 152-row prefix is exact over Q. Its rows of degree >= 28 have rank 23 on P_28, so codimension 6 [X].
- Seven descending preparations at (3i+5)/113. Their trial functionals equal the recipe's (fs, psi), checked exactly.
- The bottom stage is a preparation with a single trial T_0 = psi_0 and no free column, so its f is exactly psi_0 on
  P_29.
- Chain stages 161..167 (one-based) are at nodes (3i+7)/89. Each has f = psi_j on P_30, exact; m = (previous row,
  weight 1); and g given by the triangular substitution.
- Full rank 30 on P_29.
- H1 and H2 [P]:
  - rho = the signed row of stage 167, with functional psi_7 = eta.
  - r_j (C - x_j) = r_{j-1} along the chain (Lemma A with unit m).
  - So rho C^i lies in the span of r_167, ..., r_{167-i}. These rows have order 30 = e+1 for i <= 6, and order >= 29 = e
    for i = 7 (the bottom row).
  - After scaling, eta becomes psi(f) = int_0^1 pi(1-s) f(s) ds.
- H3 [X]:
  - pi(1 - d c_s) = 0 exactly at correction stages 2 (node 3/55) and 159 (node 8/113), one-based.
  - rho is structurally zero exactly there. Stage 159 is a preparation that is not among the independent rows chosen for
    the bottom stage, and no later row contains it.
  - Everywhere else rho_s has a nonzero residue.
- Assembly: strictly lower triangular, and c = A1 equals the designed node at all 348 stages (each prime and [I]).

## 4. Theory as used

- **Lemma A, Lemma B and Theorem E** as checked for order 50 (`../cgpt_order50_b/NOTES.md`, Section 4) apply unchanged.
  Here Theorem E has I = 7. In that re-derivation, H1 is used for rho Ct^i with i <= I and H2 for i <= I-1. The chain
  supplies both: seven chain stages of degree e+1 above a bottom row of degree e.
- **New in this construction** are the bridge (Section 3) and the implicit preparations (Section 1, item 5). Both are
  correct uses of Lemma A.
- **The free weights z_s where rho_s = 0** follow the "gen" convention, as at order 50. With the normalized convention
  the tableau differs in 651 entries (rows 190 on), and it also has order 60 [M]
  (`logs/verify60_arb8192_norm.log`, `logs/span60_2147483647_P60_norm.log`).

## 5. Controls

- **Span closure:**
  - the order-8 method `realization/nonlinear/build/methods/order8_s11.txt` passes order 8 and fails at 9;
  - the 348-stage tableau with a(200,100) += 1 and a(200,1) -= 1 fails at order 3.
- **Taylor test:** the same perturbation of the decimals fails at h^3.
- **Data checks:** six mutations are all rejected (`logs/negative60.log`):
  1. an exact g weight;
  2. a trial functional of a lower preparation (caught by the evaluation identity);
  3. a raised valuation bound of an upper preparation;
  4. a moment of an evaluation stage;
  5. a slot inside an m-combination;
  6. a chain moment.
- **Decimal comparison:** the "norm" tableau is detected as different, so the comparison can fail.

## 6. Reproduction

Python 3 with python-flint 0.9.0 and numpy. Each run takes under 30 s and under 0.4 GB on the laptop. Copy
`open6.json` (from `cgpt/order60/`) and `initial.json` (from `cgpt/order50/`) into the working folder.

    python3 code/build60.py state.pkl . 50                 # writes data60.json (22 s, 0.2 GB)
    python3 code/verify60.py data60.json mod 2147483647 tab_mod_2147483647.txt      # 3.4 s, 0.09 GB
    python3 code/verify60.py data60.json arb 8192 s348_p60_rational_1.txt           # 22 s, 0.25 GB
    python3 code/spanclose.py tab_mod_2147483647.txt 60 2147483647                  # 6 s, 0.35 GB; 61 -> fails at 61
    python3 code/taylor.py s348_p60_rational_1.txt 1 61                             # 25 s, 0.34 GB
    python3 code/claims60.py data60.json; python3 code/negative60.py data60.json

Append `norm` to the `verify60.py` commands for the other zero-weight convention.

## 7. Open

- The explicit rational entries are not computed (Section 1, item 7).
- The order test over Q without the theory is out of reach. It was run modulo three primes.
- The README's replay script was not run (no cgpt code is run).

## 8. Workstation

- A fully exact build was started on the workstation before it became unreachable. It is not used for any result.
- A local background loop (PID in the scratchpad file `c60/wait_ssh.pid`) waits for ssh and then stops that job by the
  child of its recorded PID.
- The Taylor tests first ran on the workstation with the same results; the logs here are from the laptop reruns.
