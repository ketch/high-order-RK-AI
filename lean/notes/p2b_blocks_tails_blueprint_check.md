# Independent check of the Phase II blueprint, part b (`p2b_blocks_tails_blueprint.md`)

Checker: independent agent, 2026-12-05. Scope: proof.tex Sections 5.4–5.6 (`prop:cut`, `prop:geom`,
`prop:supp`, `prop:weights`, `lem:hforms`, `lem:66`, `eq:pair`/`eq:pairC`, `lem:T4`, `lem:T5`) as
blueprinted in `lean/notes/p2b_blocks_tails_blueprint.md`, against the current proof.tex and the
blueprints of parts a, c, d, e and `phase2_interface_fixes.md`. I did not reuse `lean/scripts/p2b_*.py`.

**Verdict: pass with fixes.** Every node statement I checked is true and faithful to proof.tex (0-based
indices correct). No mathematical error in the blueprint. The fixes are (1) interface wrappers that
parts c and d need and that the blueprint does not yet provide (list in §1.3; add to
`phase2_interface_fixes.md`), and (2) a simplification found by this check: the hypotheses of
`lem:T4`(e) and `lem:T5`(c) are contradictory, so both lemmas have a shorter statement and proof and
two branches of Thm A disappear (§3.3, new item E5).

Scripts (all new, mine): `lean/scripts/check_p2b_scalar.py` (+ `.log`),
`check_p2b_tails_gb.jl` (+ `check_p2b_tails_gb.log`), `check_p2b_tails_newton.py`,
`check_p2b_supp_newton.py`, `check_p2b_cut_newton.py` (logs `check_p2b_{supp,cut}_r*.log`, `check_p2b_tails{4,5}.log`).
Workstation runs used CPUs 4–7 only, `ulimit -v 33554432`, `nohup setsid`; all jobs finished or were stopped
by PID (slow sanity runs, listed in the log header). Groebner.jl was installed in my own environment
`~/p2bcheck/jlenv` on the workstation (Julia 1.10).

## 1. Node statements: truth, faithfulness, interface (task 1)

### 1.1 Diagonal blocks, weights, lem:66 (D1–D13, W1–W8, S1–S2)

I re-derived each node by hand from proof.tex and the Lean definitions (`RKBound/Defs.lean`,
`Peel.lean`: `peelB a s b j = ∑_{j<i<s} b_i a_ij`, `dot_mulA`), and tested the vector/moment nodes on
sampled points (`check_p2b_cut_newton.py`, §4). All true; indices correct. Notes:

- D1, D2: verified algebraically (D1 uses `lam (A :: wC j) = 1/(j+2)`, `wvec a (wC j) = nodes^(j+1)`).
- D4/D5 at `q = r`, D7, D8 (`cutLam a r b = (c_{r-2}-c_{r-1}) b_{r-2} / peelB a r b (r-2)`, 0-based), D9 for
  `1 ≤ j ≤ r-2`, D10 (`peelB a r b (r-2) = b (r-1) * a (r-1) (r-2)`; `(A^{r-2}c)` lives only at index r-1):
  true, and checked numerically on 6 + 15 + 11 + (r = 6, see §4) irreducible sampled points at r = 3, 4, 5, 6,
  including the r = 3 instance that E1 is about.
- D11/D12 (prop:geom) and D13 (prop:supp): I re-did every case of the proof of D13 with the stated
  index ranges (x = 0: `k ∈ [3, r-2]` excluded via D9 for `u` at `j = k-1 ≤ r-3` and D8 at index r-2;
  x ≠ 0: ρ, σ, D9 for `u` at `j = r-4, r-3` needs r ≥ 5). Correct. D13 (iii) "r = 5 ∧ x ≠ 0 ∧ m1 ≠ 0 ∧
  m_{j+1} = x m_j" is equivalent to proof.tex's "S = {1,2,3,4}, m_j = m_1 x^{j-1}, x = c_5 ≠ 0".
- W1–W7: true. `momP ν d q k = ∑_{i≤d} q_i catMom ν (k+i)` is exactly parts c/d's
  `momR ν q k = Lmom ν (q * X^k)` with `q_i = q.coeff i`, so the normalization issue of
  interface fix 11 does not arise between parts b, c and d (all use `catMom`, i.e. `q·(1-t)^ν/ν!`).
- W8 (lem:hforms): the five cases and the three moment conditions are correct (nullspaces, §2).
- S1, S2 (lem:66): true. S2's moment identity (`qx`) and `ux = xA • deltaVec a 7 N b` checked (§2).

### 1.2 Tails (TailData, T0, TS1–TS5, T4a–e, T5a–c)

True and faithful. `TailData` with `J = p-2-k'` encodes exactly eq:pair (`hb`: `j ≤ J`), eq:pairC
(`hC`: `i+j+1 ≤ J`) and eq:deltazero applied to `v` (`hd`: `|w|+1 ≤ J`); `3 ≤ J` ⇔ `k' ≤ p-5`, `4 ≤ J`
⇔ `k' ≤ p-6`. The tail is `e..e+m-1`, `s = e+m`; `c_e` = proof.tex `c_{s-3}` (T4) / `c_{s-4}` (T5). TS4
needs `J ≥ m-1` (terms `l + r ≤ m-2` killed by `hd`), which holds. T4/T5 as wholes: §3.

### 1.3 Interface mismatches with parts a, c, d (add to `phase2_interface_fixes.md`)

Instances consumed (from p2c §1, p2d §2): part c `T-T5` (p = 9, s = 12, k' = 3, `∀ i ≤ 6, v i = 0`, so
e = 7, J = 4) and `T-wts(b)`; part d `T-T5` (p = 8, s = 11, k' = 2, e = 6, J = 4), `T-T4` (k' = 3, e = 7,
J = 3), `T-wts(a),(d)`, `T-hforms`, `T-66`. The parameters all fit part b's statements. Mismatches:

13. **Tail lemmas in polynomial form (fix 7, still open in part b).** Part b states T4/T5 on `TailData`
    with `H j := Lpoly n (Jop^[j] h)` (via T0) and nonvanishing hypothesis `d (e+3) ≠ 0`. Parts c/d call
    them with `Cat n p s a b`, `b (s-1) ≠ 0`, `nodes a (s-1) ≠ 1`, `IsRight a k' v h`, `∀ i < e, v i = 0`,
    and `H j := Lmom (n+j) h`. Part b must add the wrappers `T4_poly`/`T5_poly`: T0, part a's
    `pair_Jp_iter` (`Lmom n (Jp^[j] h) = Lmom (n+j) h`; checked, §2), and `d (s-1) ≠ 0` from part a's
    `defect` last-entry lemma. T0's `y : Word →₀ K`, `rvec`, `rpoly y` must become `IsRight`/`rcomb a y k`/
    `rpoly y k` (fix 1).
14. **T4(b) output.** Part d needs `∀ i < 3, Lmom n (X^i * (X - C c_e) * h) = 0`; part b delivers the
    recurrence `(1-c_e) H_j = (n+j+1) H_{j+1}` (j ≤ 2) and leaves the step to P_2 to "the owner of Thm A",
    who in turn expects it from part b. Nobody owns it now. It needs two identities, both checked (§2):
    `(1-c)H_j - (n+j+1)H_{j+1} = Lmom (n+j) ((X - C c) * h)` (part a's `adjC_catMom`) and
    `Lmom n ((1-X)^j * g) = (n+j)!/n! · Lmom (n+j) g`; then `1, 1-X, (1-X)^2` span `X^0, X^1, X^2`.
    Assign it to part b (`T4b_poly`, 2–3 lemmas).
15. **Weights as polynomials.** W4–W7 use `momP ν d q` with `q : ℕ → K` and "∃ i ≤ d, q i ≠ 0"; parts c/d
    (and part a's `leftcut`, which outputs `polyMom n q`) use `q : K[X]`, `natDegree ≤ d`, `q ≠ 0`, and
    `momR`/`polyMom`. Add the bridge `momR ν q = momP ν d q.coeff` (for `natDegree ≤ d`) and
    `q ≠ 0 ↔ ∃ i ≤ d, q.coeff i ≠ 0`, or state W4–W7 with `momR` directly. W4's conclusion
    "∀ i ≤ 2, q i = 0" becomes `q = 0`.
16. **Merged prop:supp + lem:hforms (fix 8, still open).** Part b provides D13 (on `Wt`/`mom`) and W8 as
    five lemmas whose hypothesis is a D13 alternative. Part d's `T-hforms` takes `Irred a 5`,
    `IsG m 5 5 a u`, `(m1,..,m4) ≠ 0` and the three equations, and returns H1–H5. Needed: one corollary
    = W1 (IsG → Wt with `mom = m`) + D13 at r = 5 + the case split S ⊆ {1,2} → H1 (m2 ≠ 0) or H2
    (m2 = 0, so m1 ≠ 0); S ⊆ {1,4} → H2 (m4 = 0), H3 (m1 m4 ≠ 0), H4 (m1 = 0); (iii) → H5 with
    `m j = m1 x^(j-1)`. Exhaustive (checked by hand; each H-form solved in §2).
17. **W7 third disjunct.** Part d states it as `m j = m 1 * x^(j-1)` (1 ≤ j ≤ 4); part b as
    `m (j+1) = x * m j`. Trivial, but state it in one form; also return `x = m 2 / m 1` (or `nodes a 4`) so
    part d can identify it with the x of H5 (part d check, §6.2).
18. **Names toward part a.** Part b's `Wt`/`mom` = part a's `InW` (fix 1: `Wt_iff`); I3 = part a's
    `Wdim_inj` at q = r (which covers r = 2 and so settles E1 in Lean); I6 `deltaVec` = part a's `defect`;
    I7 `Jop`/`Lpoly`/`polyAct` = `Jp` (fix 1: `polyJ`)/`Lmom`/`wpoly`; I8 `rvec` = `rcomb`.
19. **lem:66(b) route.** If part b uses S2 (E4), part a's instantiation `rank_66b` is not needed; and if E5
    (§3.3) is adopted, lem:66 is not used by Thm A at all (see there). Coordinate before writing Lean.

## 2. Scalar and identity checks (`check_p2b_scalar.py`, laptop, 20 PASS / 0 FAIL)

Methods differ from `p2b_weights.py`: moments as exact integrals `∫ t^k (1-t)^n/n!` (sympy), Gram–Schmidt,
nullspaces.

| check | result |
|---|---|
| `catMom n k` = beta integral, n, k ≤ 8 | PASS |
| W3: `∑_k Pc_k catMom ν (k+1+i) = 0`, i < 3, ν = 0..12, and symbolic ν (Pochhammer form) | PASS |
| `P_ν` = (ν+5)(ν+6)(ν+7) × the Gram–Schmidt monic cubic for t(1-t)^ν, ν = 0..12 | PASS |
| W6 identity `∑_j g_j catMom(1+i+j) = m_{i+2} - x m_{i+1}`; W7 identity `∑_k Pc_k m_{k+1} = 0` for deg q ≤ 2, and `= m_1 P_ν(x)` under geometric moments (E3) | PASS |
| Hankel determinants of the W2 instances (a,d) ∈ {(3,2),(2,2),(2,3),(1,3),(3,1),(2,1),(1,2)}, ν ≤ 20 | PASS (nonzero) |
| lem:hforms H1–H5: kernel dimension and form (incl. H1 with m1 = 0) | PASS |
| lem:66(b) `qx` moment identity, N ≤ 11 | PASS |
| eq:pair bridge `Lmom n (J^j h) = Lmom (n+j) h`; eq:pairC in `Lmom` form, generic h ∈ T_4, n ≤ 6 | PASS |
| T4(b) bridge to part d's form (item 14) | PASS |
| E5 identities `b^T A^{m-3} C v = b^T A^{m-3} v` when a_{s,s-1} = 0 and c = 1 on the first m-2 tail stages, m = 4, 5 | PASS |

## 3. The tail lemmas as wholes (task 3)

### 3.1 Exact elimination (`check_p2b_tails_gb.jl`, Groebner.jl 0.10.12, workstation CPU 4)

Model = the blueprint's `TailData` level, which is what Lean will prove and is stronger than the
proof.tex statement (δ is any vector with the `hd` orthogonalities, not tied to b): unknowns c_i
(free, since the columns below e are free in Lean), a_ij (j < i < m), v, b, d, and **n symbolic**;
hypotheses `hb`/`hC`/`hd` with J = m-1 (larger J only adds hypotheses), `b_{m-1} = d_{m-1} = 1`
(homogeneity), `c_{m-1} ≠ 1` and the branch conditions via Rabinowitsch variables. For each conclusion
g = 0: hypotheses + g·z = 1 must generate the unit ideal. For T4(a–c) and T5(a) I also ran a normalized
version (diagonal similarity: subdiagonal = 1, v_0 = 1; valid because these branches force them nonzero).

| lemma part | variables (incl. n and 6 auxiliary) | result (n symbolic) |
|---|---|---|
| T4(a): a32 a21 a10 v0 ≠ 0; Cv = c_e v + θAv (θ from stage e+1); eq:rec4, j = 0,1,2 | 27 | all unit ideal (PASS), also normalized |
| T4(b): c_e = c_{e+1}; Cv = c_e v; (1-c_e)H_j = (n+j+1)H_{j+1} | 27 | PASS, also normalized |
| T4(c): H1 = 0 | 27 | PASS, also normalized |
| T4(d): H2 = 0 | 27 | PASS |
| T4(e): c_e = c_{e+1} = 1 | 27 | PASS (vacuous for n ∈ ℕ, §3.3) |
| T5(a): H1 = H2 = H3 = 0 | 35 | PASS (normalized and not) |
| T5(b): H3 = 0 | 35 | PASS |
| T5(c): c_e = c_{e+1} = c_{e+2} = 1 | 35 | PASS (vacuous, §3.3) |

Sanity checks (computed modulo 2^31-1): the branch hypotheses of T4(a), (b), (c), (d) are consistent
(not the unit ideal; those of T5(a), (b) are witnessed by the points of §3.2), and a "mutant" conclusion not claimed by the lemma (e.g. `c_{e+1} = c_{e+2}` in
T4(b), `H_0 = 0` in T4(c) and in T5(a), `(c_{e+1} - c_{e+2}) v_{e+1} = 0` in T4(a)) is *not* implied, so the method can fail. Two mutants turned
out to be implied: in T4(d) also H1 = 0 (n = 0, and n symbolic with (n+1)···(n+5) ≠ 0; modulo p only, so a remark, not a
claim; not needed anywhere), while H0 = 0 is not implied there; and in T4(e) everything (the branch is empty, §3.3).

Caveat on rigor. Groebner.jl computes over Q by multi-modular F4 with rational reconstruction. Its
`certify=true` option only checks that the input reduces to 0 and that the output is a Gröbner basis; it
does not show that 1 lies in the input ideal, so for unit-ideal answers it adds nothing. I therefore ran
each unit-ideal computation with two random seeds. A false "unit" answer requires every prime used to be
bad for the system; this is very strong evidence, but not a certificate (no Lean certificate is produced).

**Coverage.** Together with T0 (checked as identities: eq:pair bridge, eq:pairC; eq:deltazero was checked
by part a's checker), this covers each of T4(a)–(e), T5(a)–(c) as a single implication, for every n (the
unit ideals were obtained with n a variable; no division by n+k occurs), at the extreme J = 3 resp. 4
(hence for all k' ≤ p-5 resp. p-6). It does not cover the Lean-specific bookkeeping (support below e,
`dot s` truncation), which is index arithmetic.

### 3.2 Numerical witnesses (`check_p2b_tails_newton.py`, workstation CPU 7)

Same model, n random in 0..6; points of chosen strata (e.g. H3 = 1; H3 = 0, a_{s,s-1} = 1, H0 = 1) found
by trust-region least squares + 80-digit SVD-Newton (residual < 1e-45); each point is assigned to its branch
and every conclusion of that branch is evaluated (tolerance 1e-35).

| lemma | strata sampled (25 random starts each) | converged points per branch | failures |
|---|---|---|---|
| T4 (m = 4) | H3 = 1; H3 = H2 = 1; H3 = 1, H2 = 0; H3 = 0, a = 1, H0 = 1; H3 = 0, a = 1, H1 = 1; H3 = 0, a = 0, H2 = 1; H3 = H2 = 0, a = 0, H0 = 1 | (a)+(b): 19, (a)+(c): 35, (d): 13, (e): 0, no-claim corner: 12 | 0 |
| T5 (m = 5) | H4 = 1; H4 = H0 = 1; H4 = 0, a = 1, H0 = 1; H4 = 0, a = 1, H2 = 1; H4 = 0, a = 0, H3 = 1; H4 = H3 = 0, a = 0, H0 = 1 | (a): 20, (b): 9, (c): 0, no-claim corner: 14 | 0 |

(a = a_{s,s-1}. Every T4 point with H3 ≠ 0 was also checked against (a). The strata "H3 = 0, a = 1,
H1 = 1" and "H4 = 0, a = 1, H2 = 1" gave no converged point, consistent with the observation in §3.1 that
(d) also forces H1 = 0.)

No branch-(e) point of T4 and no branch-(c) point of T5 was found, in agreement with §3.3. These points
also show that branches (a)–(d) of T4 and (a), (b) of T5 are non-vacuous.

### 3.3 New finding E5: the hypotheses of lem:T4(e) and lem:T5(c) are contradictory

The Gröbner runs show that the hypotheses of T4(e) (H3 = 0, a_{s,s-1} = 0, H2 ≠ 0) generate the unit
ideal once (n+1)···(n+5) ≠ 0 is added (for n symbolic without it they are consistent: n = -2 is the
exception), and those of T5(c) generate the unit ideal even for symbolic n. A two-line proof:

- T4(e). Its proof gives c_{s-3} = c_{s-2} = 1. With a_{s,s-1} = 0 this gives ACv = Av on stages s-3..s
  (row s of A does not reach stage s-1; rows s-2, s-1 only see c_{s-3}, c_{s-2}). So b^TACv = b^TAv = H1,
  while eq:pairC with (i,j) = (0,1) gives b^TACv = H1 - (n+2)H2. Hence (n+2)H2 = 0, so H2 = 0,
  contradicting H2 ≠ 0. (Word lengths 2 + k' ≤ p-2: within the budget.)
- T5(c). Its proof gives c_{s-4} = c_{s-3} = c_{s-2} = 1; with a_{s,s-1} = 0, A^2Cv = A^2v on the tail,
  so H2 = b^TA^2Cv = H2 - (n+3)H3 by eq:pairC (i,j) = (0,2), hence H3 = 0, a contradiction.

The identities ACv = Av (m = 4) and A^2Cv = A^2v (m = 5) are checked in `check_p2b_scalar.py`. So the
lemmas simplify to

- **lem:T4(d′)**: if H3 = 0 then H2 = 0 (no condition on a_{s,s-1}). Checked as a whole (unit ideal,
  n symbolic with (n+1)···(n+5) ≠ 0; also n = 0).
- **lem:T5(b′)**: if H4 = 0 then H3 = 0. Checked as a whole (unit ideal, n symbolic, no condition on n).

Consequences for proof.tex and the Lean plan (to be decided by the manager / proof owner; I did not edit
anything):
- Thm A Step 1: the third bullet (a_{11,10} = 0, H3 ≠ 0: lem:peel twice, Sp_{n+2}(6,6), lem:66(a)) and
  its Lean node A1e are unnecessary; the first two bullets become "H4 ≠ 0 ⇒ contradiction; H4 = 0 ⇒ H3 = 0".
- Thm A Step 3: row (R4) is empty and (R3) becomes "G3 = 0: G2 = G3 = 0". (R4) is the only use of
  lem:66(b); with Step 1's bullet gone, lem:66 is not used anywhere in the proof of Thm A (proof.tex cites it only at these two places, lines 914 and 1012; Thm B and rem:79 do not use it). In Lean this
  removes S1, S2 (`P2/Six.lean`) and part d's A1e/A0h-r=7 use, unless lem:66 is wanted for its own sake.
- Thm B Step 4 uses T5(b) with a_{12,11} ≠ 0 (known there); T5(b′) removes that hypothesis (harmless).
- In the tail files, T4e and T5c become contradiction lemmas: their present proofs (TS5 with a = 0, giving
  c = 1) plus one eq:pairC step. Same size; the saving is in the consumers (part d's A1e, the R4 subcase of
  A2f, and possibly S1/S2).

## 4. prop:supp at r = 5, 6, 7 and lem:hforms by an independent method (task 4)

`check_p2b_supp_newton.py`: points (A, b) with b ∈ W_r(A) (all nontrivial words |w| ≤ r-2), for every
set Z0 of prescribed vanishing moments and every js ∉ Z0 with the normalization m_js = 1; trust-region
least squares from random starts, then 80-digit SVD-Newton (residual < 1e-45); irreducibility by the
rank of P(wc), |w| ≤ r-2 (singular value > 1e-20); S from |m_j| > 1e-25. Every irreducible point must
satisfy (i), (ii) or (iii) (for (iii) also m_{j+1} = c_5 m_j).

| r | patterns (Z0, js) × starts | irreducible points | supports S observed (irreducible points) | violations |
|---|---|---|---|---|
| 5 | all 32 × 6 | 36 | {1,2,3,4} geometric with m_{j+1} = c_5 m_j (11), {4} (19), {1,4} (4), {2} (1), {1,2} (1) | 0 |
| 6 | all 80 × 6 | 31 | {5} (27), {1} (3), {2} (1) | 0 |
| 7, forbidden js ∈ {3,4,5} | 3 × 32 × 3 | 0 (no start converged at all) | – | 0 |
| 7, allowed js ∈ {1,2,6} | 3 × 32 × 3 | 7 (all with js = 6) | {6} (7) | 0 |

(Logs `check_p2b_supp_r5.log`, `_r6.log`, `_r7_js{1,...,6}.log`.) Reached supports: at r = 5 every allowed type except S = {1};
at r = 6 only {1}, {2}, {5} (not {1,2}, {1,5}). The forbidden normalizations
(m_3 = 1 or m_4 = 1 at r = 6, m_3 = 1 at r = 5 outside the geometric case) produced no irreducible point.
At r = 7 the system (57 equations, 27 unknowns) is so overdetermined that random starts rarely converge
(7 of 576 starts, 288 with an allowed and 288 with a forbidden normalization; all 7 of type (ii)); the r = 7 result is weak evidence.

`check_p2b_cut_newton.py` (same sampler, m_js = 1 for js ∈ [2, r-1]) checks on each irreducible point:
D10, prop:cut(b) (A^Tb and (C - c_r)b restricted to r-1 stages lie in W_{r-1}(A_{1:r-1}) with the stated
moments), prop:cut(c) with λ = `cutLam` (vector relation on stages 2..r and the moment relation for
j = 1..r-2), and, when all moments are nonzero, prop:geom (λ = 0, c_{r-1} = c_r, geometric moments; no
such point for r ≥ 6).

| r | irreducible points | points with all m_j ≠ 0 | scalar checks | failures |
|---|---|---|---|---|
| 3 | 6 | – | 48 | 0 |
| 4 | 15 | – | 180 | 0 |
| 5 | 11 | 2 (prop:geom checked: λ = 0, c_4 = c_5, m_{j+1} = c_5 m_j) | 186 | 0 |
| 6 | 11 | 0 (as prop:geom requires) | 220 | 0 |

(Logs `check_p2b_cut_r{3,4,5,6}.log`; 3 starts per pattern, all patterns (Z0, js).)

lem:hforms was checked by nullspaces (§2); its hypotheses come from D13 at r = 5, which is covered above.
This sampling is evidence, not proof: it reaches the components of the variety that random starts find
(listed above, e.g. r = 5: S = {1,2,3,4} geometric, {4}, {1,4}, {2}, {1,2}); it found no counterexample.

## 5. The reported gaps and routes (task 2)

- **E1 (prop:cut(a) at r = 2): confirmed, harmless.** For r = 3 the proof of (c) applies (a) to a 2-stage
  block, outside (a)'s stated range r ≥ 3. For r = 2 the claim is trivial (PW_2 ⊆ K^1; u_2 ↦ u_2) and it is
  also what cor:Wdim gives at q = r = 2. Part a's `Wdim_inj` covers q = r = 2, so Lean is unaffected. The
  r = 3 instance of prop:cut(c) also held on all 6 sampled points (§4). proof.tex fix: state (a) for r ≥ 2.
- **E2 (γ_l indexed by i): confirmed.** In lem:T5(a), Ce_i = Σ_{l≥i} γ_l e_l has coefficients depending on
  i (γ_l^{(i)}); the deduction δ^TA^rCe_i = γ^{(i)}_{4-r} δ^Te_4 and γ^{(i)}_l = 0 for l ≥ i+2 is correct.
- **E3 (prop:weights(d)(iii) without cor:hankel(c)): confirmed.** m_1 P_ν(x) = Σ_k P_k m_{k+1} =
  Σ_i q_i Σ_k P_k ∫t^{k+1+i}(1-t)^ν = 0 (identity and W3 checked, §2); needs m_1 ≠ 0, which D13(iii) gives.
- **E4 (lem:66(b) via S2): confirmed** (moment identity and `ux = xA·δ` checked). With E5 the question
  may be moot (lem:66 unused by Thm A).
- **E5 (new): see §3.3.**

## 6. Issues, summary

| # | kind | item | action |
|---|---|---|---|
| 1 | simplification (proof.tex + plan) | E5: T4(e), T5(c) vacuous; T4(d′), T5(b′); Thm A Step 1 bullet 3 and (R4) disappear; lem:66 unused by Thm A | manager / proof owner decide; part b and part d blueprints to update |
| 2 | interface | items 13–19 of §1.3 | add to `phase2_interface_fixes.md` |
| 3 | minor | blueprint §6 says the whole-branch tail checks are "not completed"; now done (§3), by a different engine | none |
| 4 | minor | under E5, T4e/T5c are restated as contradictions (same proofs + one eq:pairC step) | update statements; `P2/Six.lean` optional if lem:66 is dropped |

No mathematical error in the blueprint or in proof.tex Sections 5.4–5.6 was found.

