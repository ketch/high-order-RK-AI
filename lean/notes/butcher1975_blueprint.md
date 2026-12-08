# Blueprint: Butcher (1975), "An order bound for Runge-Kutta methods" (step I.3)

Source: J. C. Butcher, SIAM J. Numer. Anal. 12(3) (1975) 304-315. Worked from the restatement
`lean/notes/butcher1975_restated.tex` (cited as [R], with the paper's numbering) and its independent
check `lean/notes/butcher1975_restated_check.md`; the scan `literature/1975orderbound.pdf` was
consulted only for pp. 313-314 (U_3, V_3).

## Status (2026-12-04)

- **Independently checked:** `lean/notes/butcher1975_blueprint_check.md` (verdict: sound, no
  mathematical error found; minor fixes to wording and bookkeeping). Those fixes are applied in
  this version: wording of correction (b) in §2.4, the V_3 reading in §2.6/§6, NOTE numbering,
  the scaling factor in §3, and the work packages in §8.
- **WP5 (Hankel) and WP6 (rank dichotomy, staircases) are done** and committed (38246cc):
  `RKBound/Gen/Hankel.lean`, `RKBound/Gen/Rank.lean`. §8 gives their actual interfaces.
- **NOTE numbers** refer to the `\note` markers of [R] counted in order, not counting the
  example `\note{\dots}` in the introductory paragraph: 4 = "Runge-Kutta scheme" in Thm 4.3,
  5 = U_1V_1, U_2V_2 not shown, 6 = step to the three alternatives, 7 = cases (i), (ii),
  8 = printed V_3, 9 = U_3V_3 not shown, 10 = "n=0.1", 11 = Lemma 5.1 reduction,
  12 = hypothesis of Thm 4.3, 13 = s < p+n.

Target (FORMALIZATION_PLAN.md I.3, first assertion of `cor:bounds` in
`writeup/linear_spine/linear_spine.tex`): for every field K of characteristic 0, every n, p, s,
and every explicit s-stage tableau with caterpillar order p (in fact: every point of the word-only
system `Cat 0 p s`), `u n ≤ p → p + n < s`.

Status labels: **[checked]** = verified by a script in `lean/scripts/` (log next to it);
**[read]** = taken from the paper / [R], not machine-checked; **[proof]** = argument written here,
checked by hand only. Arguments that are **not Butcher's** are marked **YOURS** (i.e. written for
this blueprint).

Scripts (sympy / exact rationals; each runs in under 30 s on the laptop):

| script | log | checks |
|---|---|---|
| `order1975_engine.py` | — | shared: words, `lamG`, `catMom`, formal pairing |
| `order1975_trees.py` | `order1975_trees.log` | T' = caterpillars; word ↔ tree; γ_{m,n} = moment form; Lemmas 3.4/3.5/3.7/3.8 identities; annihilating rows/columns |
| `order1975_products.py` | `order1975_products.log` | U_1V_1, U_2V_2, U_3V_3 symbolically (free tableau) and formally; staircase pivots; the printed V_3 |
| `order1975_hankel.py` | `order1975_hankel.log` | beta-moment Hankel matrices: moments = integrals, all leading minors > 0 |
| `order1975_indices.py` | `order1975_indices.log` | u_n, Lemmas 5.1/5.2 for all p ≥ u_n, side conditions of Thm 4.3, base case |

## 0. Summary of findings

1. **Caterpillar verdict.** Every tree of T' is a rooted caterpillar (`RTree.IsCat`), and T' is
   exactly the set of rooted caterpillars with at least two vertices; T' trees of order L+2 are
   in bijection with words of length L via `spine` **[checked up to order 11; proof §1.2]**.
   With d = c and (m,n) = (1,0), the conditions of Def. 3.1 are exactly the word conditions of
   `Cat 0 p s` (no mass condition), after dropping Butcher's stage 1 (§1.4).
2. **The generalized conditions with d ≠ c, m ≠ 1 and c not equal to row sums are needed** inside
   the induction (Lemmas 3.5, 3.8 change d and m; deleting a first stage breaks c = A1). They
   need one new definition `GOrd m n p N c d a b` with free vectors c, d (§1.3).
3. **Gaps closed (YOURS):** NOTE 5 (U_1V_1, U_2V_2 entries, zero blocks), NOTE 6 (the three
   alternatives via staircase pivots), NOTE 7 (cases (i), (ii)), NOTE 8 (V_3), NOTE 9 (U_3V_3),
   NOTE 11, NOTE 12, NOTE 13, and the base case D(0) for p > 5, which the paper does not treat.
4. **Two errors in the paper, both repairable (YOURS):**
   - (a) **V_3 as printed does not work.** Its columns j > q+1 (A^{j-q-1}δ) do not vanish at
     stage 3, so the product over the stages {2,4,...,s} is not the formal product; the
     discrepancy is a nonzero polynomial multiple of a_32 c_2 d_2 **[checked, s = 7,8,9]**.
     Replacement: use the columns Cδ, A²δ, ..., A^rδ (§2.6). With this, U_3V_3 = diag(H,0)
     **[checked]**, and c^j (not c^{j-1}) in the first q columns is the correct reading.
   - (b) **"2s ≤ 3p−5 implies r(t) ≤ p for every t that occurs" is false** when p is even and
     2s = 3p−6 (e.g. (s,p) = (6,6), (9,8), both used in the induction): one entry of the
     lower-right block uses trees of order p+1. The rank argument survives because the count has
     one unit of slack exactly there (§2.4) **[checked for all pairs with p ≤ 600]**.
5. **Positivity over K:** the only use is the beta integral in (4.1); it is replaced by
   nonsingularity of a rational Hankel matrix proved over ℝ and transported to K (§3). No ordering
   on K is used anywhere else.
6. **No unresolved gap remains** in the argument as written here. Remaining doubts are listed in §6.

---

## 1. Section 3: generalized schemes

### 1.1 Indexing conventions (Butcher ↔ Lean)

Butcher's generalized scheme (3.1) "with s stages" has stages 2..s only (there is no stage 1, no
b_1, no a_{i1}). In Lean use **effective stages 0..N−1 with N = s−1**: Butcher stage i ↔ index
i−2. So

| Butcher | Lean (effective) |
|---|---|
| s stages, order p | `N = s-1`, `p` |
| c_2, c_3 | `c 0`, `c 1` |
| c_{s-1}, c_s | `c (N-2)`, `c (N-1)` |
| a_{ij} (2 ≤ j < i ≤ s) | `a (i-2) (j-2)` (only `j < i` used, as in `Tab K`) |
| b^{(l)} = b a^l | `bPow l` (iterated `peelB`, §1.5) |
| d^{(l)} = a^l d | `(mulA a)^[l] d` |
| degenerate: c_2 = 0, c_s = 1 | `Degen N c := c 0 = 0 ∧ c (N-1) = 1` |

An ordinary s-stage tableau (Lean indices 0..s−1, Butcher's 1..s) gives a generalized scheme with
N = s−1 by **shifting by one** (dropping the ordinary stage 0, where c = 0 and every word vector
vanishes, `wvec_zero`).

### 1.2 T' and rooted caterpillars **[checked; proof YOURS]**

T' ([R] p. 306) is the smallest set containing the bushes [τ^{1+l}] (l ≥ 0) and closed under
t ↦ [t τ^l] (l ≥ 0).

- Every t ∈ T' is a rooted caterpillar: a bush has only leaf children; in [t τ^l] the root has one
  non-leaf child t (t has ≥ 2 vertices) and l leaves, and t is a caterpillar by induction.
- Conversely, every rooted caterpillar with ≥ 2 vertices is in T': induction on the order, using
  `RTree.IsCat.exists_word` (already in `Caterpillar.lean`): it is `Same` as `spine w` for some w.
- Word form: spine(C^l) = [τ^{1+l}] (bush) and spine(C^l A w) = [spine(w) τ^l]. Every word is
  uniquely C^{l_k} A C^{l_{k-1}} A ⋯ A C^{l_0}, so `spine` maps words of length L bijectively
  (up to `Same`) onto T' trees of order L+2.

`order1975_trees.py`: T' generated from Butcher's definition equals the set of caterpillars of
orders 2..11 (1023 trees); the only trees of order ≤ 5 outside T' are τ and [[τ]²] (as Butcher
says); `spine` is a bijection onto T' trees of order L+2 for L ≤ 9.

**Lean consequence:** no tree-level definition of T' is needed for the proof. All conditions are
indexed by words; trees enter only through the existing bridge `CaterpillarOrder.cat`. (A
definition `RTree.InTPrime` with `InTPrime t ↔ IsCat t ∧ t ≠ leaf` is optional documentation; it
is not on the critical path.)

### 1.3 (m,n)-conditions in moment form **[checked]**

For t = spine(w), the recursion (3.2)-(3.5) gives Φ(t) = b^T (w d), where the word acts with the
**free** vector c for the letter C and with a for A, applied to **d** (not to c)
**[checked symbolically, s = 6, |w| ≤ 5]**. With (3.6),

    1/γ_{m,n}(spine w) = lamG(m,w) · catMom(n, |w|+m),
    lamG(m,[]) = 1/m!,  lamG(m, A::w) = lamG(m,w)/(|w|+m+1),  lamG(m, C::w) = lamG(m,w),

**[checked: |w| ≤ 9, 1 ≤ m ≤ 5, 0 ≤ n ≤ 5]**. Interpretation: d ↔ x^m/m!, C ↔ multiplication by x,
A ↔ ∫_0^x, b^T ↔ ∫_0^1 (1−x)^n/n! (·) dx; `catMom n k = k!/(n+k+1)!` is already in `Defs.lean`.
Also lamG(1,w) = `lam w` **[checked]**, and γ_{1,0} = γ on T' **[checked]** (Thm 3.3).

Proposed Lean definitions (new file, e.g. `RKBound/Gen/Defs.lean`):

```lean
def mulCv (c v : Vec K) : Vec K := fun i => c i * v i
def actG (a : Tab K) (c : Vec K) : Word → Vec K → Vec K
  | [], v => v
  | Letter.A :: w, v => mulA a (actG a c w v)
  | Letter.C :: w, v => mulCv c (actG a c w v)
def lamG (m : ℕ) : Word → K
  | [] => 1 / (m.factorial : K)
  | Letter.A :: w => lamG m w / ((w.length : K) + m + 1)
  | Letter.C :: w => lamG m w
/-- Butcher's (m,n) order p for the generalized scheme with N effective stages. -/
def GOrd (m n p N : ℕ) (c d : Vec K) (a : Tab K) (b : Vec K) : Prop :=
  ∀ w : Word, w.length + 2 ≤ p → dot N b (actG a c w d) = lamG m w * catMom n (w.length + m)
def GenOrder (p N : ℕ) (c d : Vec K) (a : Tab K) (b : Vec K) : Prop := ∃ m n, GOrd m n p N c d a b
def Degen (N : ℕ) (c : Vec K) : Prop := c 0 = 0 ∧ c (N - 1) = 1
def AllDegen (K) [Field K] (N p : ℕ) : Prop := ∀ c d a b, GenOrder (K := K) p N c d a b → Degen N c
def NoGen (K) [Field K] (N p : ℕ) : Prop := ∀ c d a b, ¬ GenOrder (K := K) p N c d a b
```

Remarks. (i) Butcher requires m ≥ 1. Every argument below works for all m ∈ ℕ (Lemma 3.8 divides
by m+1, the Hankel matrices are positive definite for m ≥ 0 **[checked m = 0]**); quantifying over
all m only strengthens `AllDegen`/`NoGen` hypotheses and conclusions consistently, so take m ∈ ℕ.
(ii) T' excludes τ, so there is no b^T 1 condition: the system is word-only, like `Cat`.
(iii) `act a w v = actG a (nodes a) w v` (rfl-level induction) links to the existing API.

**Why the generalization is needed.** Lemma 3.5 replaces d by A d and m by m+1, Lemma 3.8 replaces
d by c∘d/(m+1) and m by m+1, Lemma 3.4 replaces n by n+1; and after deleting a first stage the
remaining c is no longer the row sum vector of the remaining a. None of these is expressible in
`IsG`/`Cat`, which hard-wire c = `nodes a` and d = c. So `GOrd` with free c, d is required.

### 1.4 Specialization (Thm 3.3): ordinary tableau → generalized scheme **[proof]**

For an ordinary tableau (a, b) with s stages define `c' i = nodes a (i+1)`, `d' = c'`,
`a' i j = a (i+1) (j+1)`, `b' i = b (i+1)`. Then

- `actG a' c' w c' i = wvec a w (i+1)` (induction on w; in the A step the dropped term is
  `a (i+1) 0 * wvec a w 0 = 0` by `wvec_zero`);
- `dot s b v = dot (s-1) b' (v ∘ succ)` when `v 0 = 0` (`Finset.sum_range_succ'`);
- `lamG 1 = lam`, so `Cat 0 p s a b → GOrd 1 0 p (s-1) c' c' a' b'` (exact translation; the word
  condition for w is the (1,0) condition for spine(w)).

The conditions of Def. 3.1 with d = c, (m,n) = (1,0) are therefore **exactly** the word conditions
of `Cat 0 p s` (and `Cat n p s` gives (1,n)). The mass condition b^T 1 = 1 is never used.

### 1.5 Stage-reduction lemmas **[checked identities; proofs read + YOURS in Lean form]**

All four are one-line consequences of `GOrd` plus a moment identity (all **[checked]** in
`order1975_trees.py`, |w| ≤ 8, 0 ≤ m,n ≤ 6):

| lemma | new scheme | (m,n), order, N | identity used |
|---|---|---|---|
| 3.4 (peel) | b ↦ `peelB a N b` (= b A) | (m, n+1), p−1, N−1 | `lamG m (A::w) * catMom n (k+1) = lamG m w * catMom (n+1) k`, k = \|w\|+m (from `catMom_succ_div`) |
| 3.5 (shift) | d ↦ A d, then drop stage 0 | (m+1, n), p−1, N−1 | `lamG m (w ++ [A]) = lamG (m+1) w` |
| 3.7 (weight) | b ↦ b(1−c)/(n+1) | (m, n+1), p−1, N | `catMom_sub` |
| 3.8 (scale) | d ↦ c d/(m+1) | (m+1, n), p−1, N | `lamG m (w ++ [C]) = (m+1) * lamG (m+1) w` |

Lean notes.
- 3.4: `dot_mulA` gives `dot N b (mulA a v) = dot (N-1) (peelB a N b) v`.
- 3.5: `actG a c (w ++ [A]) d = actG a c w (mulA a d)`; then "drop the first stage" (below).
- Butcher's tree maps t ↦ t' in the proofs of 3.5, 3.8 are, in word form, w ↦ w ++ [A] and
  w ↦ w ++ [C] (appending at the innermost end) **[checked via the identities above]**.

Structural lemmas needed (all **[proof]**, elementary):

- **Locality.** `actG a c w v i` depends only on `c j`, `v j` (j ≤ i) and `a i' j'` (j' < i' ≤ i).
- **Linearity.** `actG a c w` is K-linear in v.
- **Vanishing.** If `v j = 0` for all j < k then `actG a c w v j = 0` for j < k + (#A in w); in
  particular `(mulA a)^[t] v j = 0` for j < t.
- **Drop first stage.** If `d 0 = 0`: `GOrd m n p N c d a b → GOrd m n p (N-1) (c∘succ) (d∘succ)
  (fun i j => a (i+1) (j+1)) (b∘succ)` (every `actG … d` vanishes at 0).
- **Drop last stage.** If `b (N-1) = 0`: `GOrd m n p N … → GOrd m n p (N-1) …` (`dot` only).
- **Pad.** `GOrd m n p N c d a b → GOrd m n p (N+1) c' d a (cut N b)` for any `c'` agreeing with c
  below N (locality + `dot_cut`).
- **Iterates.** `bPow 0 = b`, `bPow (l+1) = peelB a (N-l) (bPow l)`; 3.4^l gives
  `GOrd m (n+l) (p-l) (N-l) c d a (bPow l)`; 3.5^l gives `GOrd (m+l) n (p-l) (N-l)` on the stages
  l..N−1 with d ↦ (A^l d) shifted. Leading values (0-based):
  `bPow l (N-1-l) = b (N-1) * ∏_{u<l} a (N-1-u) (N-2-u)` and
  `((mulA a)^[l] d) l = (∏_{u<l} a (u+1) u) * d 0`.

### 1.6 Propagation of nonexistence (Thm 3.6) **[read; proof trivial]**

`NoGen K N p → NoGen K (N+l) (p+l)`: from an (N+l)-scheme apply 3.4 l times. Base fact used later:
**`NoGen K 2 4`** (Butcher (3,4); [R] §5): for w = AA, `actG a c [A,A] d` vanishes at indices 0, 1
(vanishing lemma), so `dot 2 b … = 0`, but the right side `lamG m [A,A] * catMom n (m+2) ≠ 0`
(char 0). Hence `NoGen K (S-1) (S+1)` for all Butcher S ≥ 3, i.e. `NoGen K N (N+2)` for N ≥ 2.

---

## 2. Section 4: degeneracy

Throughout, a scheme with N effective stages has (m,n)-order p (`GOrd m n p N c d a b`); Butcher's
s is N+1. Indices are 0-based effective stages.

### 2.1 Lemma 4.1 **[read; Lean form YOURS]**

`AllDegen K (N+1) p → NoGen K N p`. Given an N-stage scheme, pad (§1.5) with
`c' = Function.update c N 0`, `b' = cut N b`, d and a unchanged. It has order p, so it is
degenerate: `c' N = 1`; but `c' N = 0`, so `(0:K) = 1`. (For N = 0 the same argument works.)

### 2.2 Theorem 4.2 **[read; Lean form YOURS]**

`AllDegen K N p → NoGen K (N+1) (p+1)`. Given an (N+1)-stage scheme of (m,n)-order p+1:
3.4 gives a scheme on stages 0..N−1 of order p, so `c 0 = 0`, `c (N-1) = 1`; 3.5 gives one on
stages 1..N, so `c 1 = 0`, `c N = 1`. Then 3.7 gives weights b(1−c)/(n+1) vanishing at N−1 and N;
dropping these two last stages gives an (N−1)-stage scheme of order p, contradicting Lemma 4.1.
Combined with Thm 3.6: **`AllDegen K N p → ∀ l ≥ 1, NoGen K (N+l) (p+l)`** (`noGen_of_allDegen`).

### 2.3 Theorem 4.3, statement in Lean form

Butcher's statement says "nondegenerate Runge-Kutta scheme"; the generalized schemes (3.1) are
meant ([R] NOTE 4; the check file agrees). With s = N+1, q = ⌊(p−1)/2⌋, r = ⌊(s−q)/2⌋:

```lean
theorem thm43 {N p : ℕ} (hp5 : 5 ≤ p) (h1 : p + 2 ≤ 2 * (N + 1)) (h2 : 2 * (N + 1) + 5 ≤ 3 * p)
    (hH : AllDegen K (N - 1 - r) (p - r)) : AllDegen K N p
  -- where q := (p - 1) / 2, r := (N + 1 - q) / 2
```

(Butcher's smaller scheme has s−1−r stages, i.e. N−1−r effective ones.) `5 ≤ p` is added: it
excludes only Butcher's (s,p) = (3,4), the one pair with p+2 ≤ 2s ≤ 3p−5 where r ≤ s−3 fails
**[checked, p ≤ 600]**; Theorem 4.3 is never applied there.

Index facts (all by `omega` from the hypotheses; **[checked]** for every pair with p ≤ 600):
r ≥ 1; 2q+1 ≤ p; q+r+2 ≤ p; r ≤ N−2; with e := (2r+3) − p (truncated), e ≤ 1 and
N − 1 + q + e < 2(q+r).

Consequences of the hypothesis hH used below (Thm 4.2 and its iterate):
- (H1) `NoGen K (N-r) (p-r+1)` (Butcher (s−r, p−r+1));
- (H2) `NoGen K (N-2) (p-1)` if r ≥ 2 (l = r−1).

### 2.4 The three pairs and their products (NOTES 5, 6, 9) **[checked; analysis YOURS]**

Represent each row of U as a left operator X (row vector b^T X) and each column of V as a right
operator Y (column vector Y d), both K-combinations of words. With rows/columns indexed 0-based
(i, j < q; t < r for the last r):

| pair | rows X | columns Y | stages used | why the omitted stage is harmless |
|---|---|---|---|---|
| 1 (U_1,V_1) | i<q: A C^i; t: β A^t, β = A − AC − (n+2)AA | j<q: C^j; t: A^t δ, δ = C − (m+1)A | 0..N−2 | rows vanish at N−1 (b^T A has no last entry) |
| 2 (U_2,V_2) | i<q: C^i; t: γ A^t, γ = 1 − C − (n+1)A | j<q: C^j A; t: A^t ε, ε = CA − (m+2)AA | 1..N−1 | columns vanish at 0 |
| 3 (U_3,V_3), case c_3 = 0 | as pair 2 | j<q: C^{j+1}; t=0: Cδ; t ≥ 1: A^{t+1}δ (**corrected**, §2.6) | all but 1 | columns vanish at 1 when `c 1 = 0` |

These are Butcher's U_1, V_1, U_2, V_2, U_3 exactly (`order1975_products.py`, Part 1: the
literal matrix products equal the formal products b^T X Y d summed over all stages, for
(s,q,r) = (7,2,2), (8,3,2), (9,2,3), free symbolic tableau, symbolic m, n).

**Annihilation (YOURS, [checked]):** in the polynomial model the row functionals b^T β and
b^T γ and the column vectors δ d and ε d represent zero (e.g. δ d ↔ x·x^m/m! − (m+1)x^{m+1}/(m+1)!
= 0). Concretely, b^T β w d = 0, b^T γ w d = 0, b^T w δ d = 0, b^T w ε d = 0 for every word w within the order
(checked for |w| ≤ 8, m,n ≤ 6), with proofs from `catMom_sub`, `catMom_succ_div` and the `lamG`
append identities:
- β: λ[M(k+1)/(k+1) − M(k+2)/(k+2) − (n+2)M(k+2)/((k+1)(k+2))] = 0, M = catMom n;
- γ: M(k) − M(k+1) − (n+1)M(k+1)/(k+1) = 0;
- δ: lamG m (w++[C]) = (m+1) lamG m (w++[A]);  ε: lamG m (w++[C,A]) = (m+2) lamG m (w++[A,A]).

**Products (formal, [checked] for 1 ≤ q,r ≤ 6, 0 ≤ m,n ≤ 3):** each product is diag(H, 0) with

    H1_{ij} = (i+j+m−2)!/(m!(i+j+m+n)!)        (1-based; Butcher's U_1V_1)
    H2_{ij} = (i+j+m−1)!/((m+1)!(i+j+m+n)!)    (Butcher's U_2V_2)
    H3_{ij} = (i+j+m−1)!/(m!(i+j+m+n)!)        (corrected U_3V_3)

In 0-based form `H1 = catMom (n+1) (i+j+m) / m!`, `H2 = catMom n (i+j+m+1) / (m+1)!`,
`H3 = catMom n (i+j+m+1) / m!`, i.e. positive rational multiples of the Hankel matrices
`hank a b q := (catMom b (i+j+a))_{i,j<q}` with (a,b) = (m, n+1), (m+1, n), (m+1, n).

**Word lengths.** Longest word in each block: upper-left 2q−1, off-diagonal blocks q+r,
lower-right 2r+1 (in entry (t,t') the length is 3+t+t') **[checked]**. A word w is covered by the
conditions iff |w|+2 ≤ p. Since 2q+1 ≤ p and q+r+2 ≤ p, all blocks except the lower-right are
determined. **Correction (b):** Butcher asserts that 2s ≤ 3p−5 makes every tree that occurs have
order ≤ p. This fails when p is even and 2s = 3p−6 (exactly these pairs, **[checked]** p ≤ 600):
then 2r+3 = p+1 and the entry (r−1, r−1) of the lower-right block contains words of length
2r+1 = p−1 (trees of order p+1), e.g. b^T AC·AA·C d at (s,p) = (6,6). This entry is not
determined by the conditions of order ≤ p (whether the full polynomial system forces its value is
not shown, and the repair does not need it). The check file gives the (6,6) entry of U_1V_1 in
full: b^T(AAAC − 2AAAA − ACAAC + 2ACAAA − 2AAAAC + 4AAAAA) d, whose words of length 5 are
distinct with nonzero coefficients. The pairs (6,6) and (9,8) are reached by the induction (p = 2n+6 ≥ u_n only for
n = 0, 1). **Repair (YOURS):** in general the undetermined entries (t,t') have t+t' ≥ p−4, hence
lie in rows t ≥ p−3−r, so the lower-right block Z has rank ≤ e = (2r+3)−p ≤ 1. So
rank(UV) ≤ q+e, and the rank count below has the needed slack.

**Rank dichotomy (YOURS, generalizing Butcher's count).** Let κ be the N−1 stages used. If U
(rows independent) and V (columns independent) both had rank q+r, Sylvester gives
rank(UV) ≥ 2(q+r) − (N−1) > q + e ≥ rank(UV), a contradiction (index fact above). Hence
either (U) some α ≠ 0 has αU = 0, or (V) some β ≠ 0 has Vβ = 0. In case (U), αUV = 0; its first q
columns read α_{<q} H = 0 (the lower-left block is exactly zero), so α_{<q} = 0 by §3: the last r
rows are dependent. In case (V) symmetrically (upper-right block exactly zero) the last r columns
are dependent. The corner entry is never used.

**Staircases and the three alternatives (NOTE 6; pair 3: NOTE 9; YOURS).** Pivot structure (0-based effective
stages; **[checked]** symbolically for s = 7, 8, 9; proofs by the vanishing/leading-value lemmas of
§1.5):

| pair | last-r vector t (t < r) | zero beyond | pivot index | pivot value |
|---|---|---|---|---|
| 1 rows | β A^t | k > N−2−t | N−2−t | (1−c_{N−2}) · b_{N−1} ∏_{u≤t} a_{N−1−u, N−2−u} |
| 1 cols | A^t δ | k < t | t | c_0 d_0 ∏_{u<t} a_{u+1,u} |
| 2 rows | γ A^t | k > N−1−t | N−1−t | (1−c_{N−1}) · b_{N−1} ∏_{u<t} a_{N−1−u, N−2−u} |
| 2 cols | A^t ε | k < t+1 | t+1 | c_1 · a_{10} d_0 ∏_{u<t} a_{u+2,u+1} |
| 3 rows | γ A^t (stage 1 omitted) | as pair 2 | N−1−t (≥ 2 since r ≤ N−2) | as pair 2 |
| 3 cols | t=0: Cδ; t≥1: A^{t+1}δ | k < pivot | 0; t+1 | c_0² d_0; c_0 d_0 ∏_{u≤t} a_{u+1,u} |

A family of vectors with nonzero pivots at distinct positions, each vanishing beyond (before) its
pivot, is linearly independent on any stage set containing the pivots. So dependence forces some
pivot to vanish; since each later pivot is an earlier one times further factors, the **last**
product vanishes. The alternatives, each closed with §1.5 and (H), (H1), (H2):

| pair | low-rank side | vanishing product | consequence |
|---|---|---|---|
| 1 | U | (1−c_{N−2}) · bPow r (N−1−r) | c_{N−2} = 1, or: 3.4^r, drop last → order p−r on N−1−r stages → degenerate by hH → **c_0 = 0** |
| 1 | V | c_0 · (A^{r−1}d)_{r−1} | c_0 = 0, or: 3.5^{r−1}, drop first → order p−r+1 on N−r stages, contradicts (H1) |
| 2 | U | (1−c_{N−1}) · bPow (r−1) (N−r) | c_{N−1} = 1, or: 3.4^{r−1}, drop last → contradicts (H1) |
| 2 | V | c_1 · (A^r d)_r | c_1 = 0, or: 3.5^r, drop first → order p−r on N−1−r stages (stages r+1..N−1) → degenerate → **c_{N−1} = 1** |
| 3 | U | as pair 2 U | c_{N−1} = 1 or contradiction |
| 3 | V | c_0 · (A^r d)_r (covers d_0 = 0) | c_0 = 0, or as pair 2 V → c_{N−1} = 1 |

This reproduces Butcher's text: pair 1 ⇒ c_2 = 0 or c_{s−1} = 1; pair 2 ⇒ c_s = 1 or c_3 = 0 (his
"b_s = 0" alternative is contained in the vanishing product). The step "Lemma 3.4 with l = r gives
a scheme with s−1−r stages" in [R] needs the extra deletion of the last stage, whose weight
b^{(r)}_{s−r} = b_s a_{s,s−1}⋯a_{s−r+1,s−r} vanishes; with that it is correct.

Summary lemmas (Lean names proposed):
- `pair1 : c 0 = 0 ∨ c (N-2) = 1`
- `pair2 : c (N-1) = 1 ∨ c 1 = 0`
- `pair3 : c 1 = 0 → c 0 = 0 ∨ c (N-1) = 1`

### 2.5 Cases (i), (ii) (NOTE 7) **[proof YOURS, following Butcher's sketch]**

- `case_i : c 0 = 0 → c 1 = 0 → c (N-1) = 1`. By 3.8, d' = c∘d/(m+1) vanishes at 0 and 1;
  dropping the first stage twice gives an (N−2)-stage scheme of order p−1 (stages 2..N−1, same
  last stage). If r ≥ 2 this contradicts (H2). If r = 1 then (N−2, p−1) = (N−1−r, p−r), so hH
  makes it degenerate, and its last c is c_{N−1} = 1.
- `case_ii : c (N-2) = 1 → c (N-1) = 1 → c 0 = 0`. By 3.7 the weights b(1−c)/(n+1) vanish at
  N−2, N−1; drop the last two stages: an (N−2)-stage scheme of order p−1 with the same first
  stage. r ≥ 2: contradicts (H2); r = 1: degenerate by hH, so c_0 = 0.
- r ≥ 1 follows from p+2 ≤ 2s (index facts).

**Assembly (YOURS).** From `pair1` and `pair2`: (iv) c_0 = 0 ∧ c_{N−1} = 1: done. (i) c_0 = c_1 = 0:
`case_i`. (ii) c_{N−2} = c_{N−1} = 1: `case_ii`. (iii) c_1 = 0 ∧ c_{N−2} = 1: `pair3` gives c_0 = 0
(then (i)) or c_{N−1} = 1 (then (ii)). In all cases `Degen N c`.

### 2.6 V_3 (NOTE 8): which reading is correct **[checked; correction YOURS]**

Scan p. 314 (checked): for j ≤ q the entries are c^j d (not c^{j−1}); for j = q+1, c(cd −
(m+1)d^{(1)}); for j > q+1, a single line (A^{j−q−1}(cd − (m+1)d^{(1)}))_{k+2} for every k,
so row k = 1 uses stage 3, while every other line of U_3 and V_3 uses stage 2 for k = 1.

- **c^j is correct and essential:** with c_3 = 0 the first q+1 columns then vanish at stage 3, so
  dropping stage 3 changes nothing, and the upper-left block becomes b^T C^{i+j−1} d = H3.
  With c^{j−1} the (1,1) entry would miss b_3 d_3.
- **The j > q+1 columns cannot be used as printed (any reading of row k = 1).** A δ has the entry
  a_32 c_2 d_2 at stage 3, so the restricted product differs from the formal one; the
  discrepancies printed by `order1975_products.py` are all multiples of a_32 c_2 d_2 (e.g.
  (1, q+2): a_32 c_2 d_2 (b_2 − b_3)), not forced to vanish by anything available in case (iii).
  Butcher's text gives no computation for U_3V_3, so the paper does not show how this is handled.
- **Replacement:** columns Cδ, A²δ, …, A^rδ (one more A than Butcher's). These vanish at stage 3,
  the product is diag(H3, 0) (word lengths as for pair 1: longest q+r off-diagonal, 2r+1
  lower-right) **[checked]**, and the pivots sit at stages 2, 4, 5, …, r+2 of the reduced stage
  set **[checked]**, giving c_2 = 0 or c_s = 1 as Butcher states.
- **Possible reading (interpretation, not stated in the paper; observed by the independent
  check).** The replacement is the printed last line of V_3 with the exponent a^{(j−q−1)} changed
  to a^{(j−q)}. With that one change the k = 1 ambiguity also disappears: for j ≥ q+2,
  A^{j−q}δ d vanishes at both stage 2 and stage 3, so "stage k+2 for every k" and "stage 2 for
  k = 1" give the same matrix. The printed V_3 is therefore consistent with a misprint of one
  character in the exponent.

---

## 3. The beta-moment matrix (4.1) for arbitrary q **[plan YOURS; small cases checked]**

Statement needed (K any field of characteristic 0; a, b, q arbitrary naturals):

```lean
theorem hank_vecMul_injective [CharZero K] (a b q : ℕ) (α : Fin q → K)
    (h : ∀ j : Fin q, ∑ i, α i * (catMom b (i + j + a) : K) = 0) : α = 0
```

(and the column version, identical by symmetry). Butcher's (4.1) is this with (a,b) = (m, n+1)
after multiplying by m!; pairs 2, 3 use (m+1, n), after multiplying by (m+1)! (pair 2,
H2 = hank(m+1,n)/(m+1)!) resp. m! (pair 3, H3 = hank(m+1,n)/m!). (Done in WP5; the Lean
statement is in §8.)

Proof plan:
1. **Rational matrix.** `hankQ a b q : Matrix (Fin q) (Fin q) ℚ := fun i j => catMom b (i+j+a)`.
   Its image in K is `(hankQ a b q).map (algebraMap ℚ K)` (`catMom` is a quotient of factorial
   casts; `map_div₀`, `map_natCast`).
2. **Beta integral over ℝ.** `∫ x in (0:ℝ)..1, x^k * (1-x)^b / b! = catMom b k`, by induction on b:
   b = 0 is `integral_pow`; for b+1 use (1−x)^{b+1} = (1−x)^b − x(1−x)^b, linearity, and
   `catMom_sub` (k! (b+1)/(…)). **[checked: sympy integrals for k ≤ 6, b ≤ 3]**
3. **Positive definiteness over ℝ.** For x ∈ ℝ^q, x^T H x = ∫_0^1 P(t)² t^a (1−t)^b / b! dt with
   P = Σ x_i t^i. If x ≠ 0, P is a nonzero polynomial with finitely many roots; pick t₀ ∈ (0,1)
   with P(t₀) ≠ 0; the integrand is continuous, ≥ 0 on [0,1], and > 0 at t₀, so the integral is
   > 0 (e.g. positivity on a small interval around t₀ plus monotonicity of the integral in the
   domain for nonnegative integrands; exact Mathlib lemma names to be found by the implementer).
   Hence `PosDef`, so `det > 0` (`Matrix.PosDef.det_pos`).
4. **Transfer.** `det (hankQ …) ≠ 0` in ℚ because its image in ℝ is `det` of the real matrix
   (`RingHom.map_det`) and `algebraMap ℚ ℝ` is injective; then the image in K is nonzero by
   injectivity of `algebraMap ℚ K` (char 0). A square matrix with nonzero determinant has trivial
   left and right kernels (`Matrix.vecMul`/`mulVec` injectivity lemmas from `IsUnit det`).

Checks: all leading principal minors of `hankQ a b q` are > 0 for 1 ≤ q ≤ 8, 0 ≤ a,b ≤ 6
(`order1975_hankel.py`); these finite checks are sanity checks only, the theorem is for all q.
Alternative (not pursued): the closed-form Hankel determinant of beta moments via Jacobi
polynomials; heavier to formalize.

---

## 4. Section 5 **[checked indices; induction and final step YOURS where marked]**

### 4.1 The sequence u

```lean
def u : ℕ → ℕ
  | 0 => 5
  | n + 1 => (4 * u n + 2 * n + 3) / 3
```

u_0..u_9 = 5, 7, 11, 17, 25, 37, 53, 75, 105, 146 **[checked]** (indexing tests u_0..u_3 = 5, 7,
11, 17: `by decide`/`norm_num [u]`). `u_ge : 2 * n + 5 ≤ u n` by induction and `omega`
(u_{n+1} ≥ ⌊(10n+23)/3⌋ ≥ 2n+7) **[checked n < 200]**.

### 4.2 Lemma 5.1 (NOTE 11 closed, YOURS)

For s = p+n: p+2 ≤ 2s ⟺ p+2n ≥ 2, and 2s ≤ 3p−5 ⟺ p ≥ 2n+5. Both are monotone in p, so they
hold for every p ≥ u_n ≥ 2n+5 (this is the missing reason for "it suffices to take p = u_n").
Lean: `omega` from `u_ge`.

### 4.3 Lemma 5.2

With s = p+n+1, q = ⌊(p−1)/2⌋, r = ⌊(s−q)/2⌋: p − r ≥ u_n and s−1−r = (p−r)+n. Butcher's
reduction to p = u_{n+1} is fine (raising p and s by 1 raises r by ≤ 1), but Lean needs none of it:
`omega` proves `U ≤ p - r` from `(4*U + 2*n + 3)/3 ≤ p` for an arbitrary natural U (no failures
for any U ≤ 199, n < 30 in the script) **[checked for all p ∈ [u_n, u_n+300], n ≤ 40]**.

### 4.4 Induction (NOTE 12, YOURS) and base case (gap in the paper, YOURS)

`D n : Prop := ∀ p, u n ≤ p → AllDegen K (p + n - 1) p` (Butcher: every scheme with s = p+n stages
and order p is degenerate).

- **Base D 0.** Butcher only treats s = p = 5, but the step from n = 0 to n = 1 needs D 0 for all
  p ≥ 5 (Lemma 5.2 gives p−r ≥ 5, not = 5). Proof for every p ≥ 5: apply `thm43` with N = p−1.
  Side conditions: p+2 ≤ 2p and 2p+5 ≤ 3p. Its hypothesis is `AllDegen K (p-2-r) (p-r)`, a
  scheme of Butcher type (S, S+1) with S = p−1−r ≥ 3 **[checked p < 2000]**; such schemes do not
  exist (`NoGen K 2 4` and Thm 3.6, §1.6), so the hypothesis holds vacuously.
- **Step D n → D (n+1).** Let p ≥ u_{n+1}, N = p+n. Side conditions of `thm43`: Lemma 5.1 for
  n+1. Its hypothesis `AllDegen K (N-1-r) (p-r)`: by Lemma 5.2, p−r ≥ u_n and N−1−r = (p−r)+n−1,
  so it is `D n` at p−r. This is exactly what [R] NOTE 12 asks for: the hypothesis of Theorem 4.3
  ("no nondegenerate (s−1−r)-stage scheme of order p−r") is the induction hypothesis at the
  smaller order p−r, quantified over all orders ≥ u_n.

### 4.5 Final deletion and padding (NOTE 13, YOURS for s < p+n)

```lean
theorem butcher1975 [CharZero K] {n p s : ℕ} {a : Tab K} {b : Vec K}
    (h : Cat 0 p s a b) (hp : u n ≤ p) : p + n < s
```

Proof: suppose s ≤ p+n. Pad: `Cat 0 p (p+n) a (cut s b)` (`IsG.pad`; this is the case s < p+n
the paper does not mention). Specialize (§1.4): an (p+n−1)-stage generalized scheme of (1,0)-order
p with d' = c'. By `D n` it is degenerate, so c'_0 = 0 = d'_0. Drop the first stage: a
(p+n−2)-stage scheme of order p. Lemma 4.1 with `D n` (`AllDegen (p+n-1) p → NoGen (p+n-2) p`)
gives the contradiction. Then

```lean
theorem butcher1975_cat [CharZero K] (h : CaterpillarOrder a b s p) (hp : u n ≤ p) : p + n < s :=
  butcher1975 h.cat hp
```

and the finite-matrix version via `mCaterpillarOrder_iff`. Regression examples: n = 0, p = 5, 6 ⇒
s ≥ 6, 7; n = 1, p = 7 ⇒ s ≥ 9 (u_1 = 7).

---

## 5. Uses of ordering, reality, positivity (item 5)

| place | use in the paper | over a general char-0 field K |
|---|---|---|
| (4.1) | multiply by α_j, sum, get ∫x^m(1−x)^{n+1}P² = 0, conclude P = 0 (needs α real) | §3: a **rational** matrix is shown nonsingular over ℝ (positivity happens in ℝ, on rational data), and its determinant is mapped into K. No order on K. |
| factorials, (m+1), (n+1), lamG, catMom | nonzero, implicitly | `Nat.cast_ne_zero` (char 0) |
| `NoGen K 2 4` | "a zero and a nonzero value" | right side `lamG m [A,A] * catMom n (m+2) ≠ 0` by char 0 |
| Lemma 4.1 | 0 ≠ 1 | field axiom |
| alternatives | "product = 0 ⇒ a factor = 0" | no zero divisors in a field |
| ranks | real matrices | rank / Sylvester over any field |
| Lemmas 5.1, 5.2, u increasing | integer inequalities | ℕ, `omega` |

No inequality on tableau entries (no "c_i ∈ [0,1]", no sign of b) is used anywhere.

---

## 6. Remaining doubts and limits of the checks

- The staircase/pivot formulas (§2.4) and the equality "restricted product = formal product" were
  checked symbolically only for Butcher s = 7, 8, 9 with (q,r) = (2,2), (3,2), (2,3). The general
  statements follow from the vanishing/leading-value lemmas of §1.5 and are proved by hand here;
  they are not machine-checked for general s until the Lean proofs exist.
- The formal block structure diag(H,0) and the word-length formula max(2q−1, q+r, 2r+1) were
  checked for 1 ≤ q,r ≤ 6, 0 ≤ m,n ≤ 3; the general proof is the four annihilation identities,
  which are checked for |w| ≤ 8, m,n ≤ 6 and follow from `catMom_sub`/`catMom_succ_div`.
- The index facts of Theorem 4.3 were checked for p ≤ 600 and the Lemma 5.1/5.2 facts for n ≤ 40
  (and for arbitrary U ≤ 199 in place of u_n); in Lean they are `omega` goals, so this is only a
  sanity check that the statements are right.
- Hankel positivity was checked only for q ≤ 8, a,b ≤ 6; the general proof is §3 (not
  machine-checked). I did not check which exact Mathlib lemmas give positivity of the integral;
  the plan's step 3 may take some work.
- The replacement V_3 (§2.6) is my construction. I do not know what Butcher intended for the
  columns j > q+1; I only showed that the printed version, read either way at k = 1, does not give
  a product of the stated form, and that the replacement does. The independent check notes that
  the replacement is the printed line with a^{(j−q−1)} → a^{(j−q)} (§2.6); this is a plausible
  reading of a misprint, not something the paper states.
- No numerical experiment was made on actual schemes (e.g. random points of GOrd); none is needed
  for the logic, but a non-vacuity check (e.g. a 6-stage order-5 ordinary method satisfies
  `Cat 0 5 6`, consistent with u_0 = 5 ⇒ s ≥ 6) would be cheap in Lean.

## 7. Corrections and additions to `butcher1975_restated.tex` (not edited there)

1. Thm 4.3 statement: "Runge-Kutta scheme" means generalized scheme (agrees with [R]'s NOTE 4).
2. Thm 4.3 proof, "2s ≤ 3p−5 implies r(t) ≤ p for every t that occurs": **false** for p even,
   2s = 3p−6 (one entry of the lower-right blocks needs order p+1); repaired by the rank slack
   (§2.4).
3. Rows of U_1 ⇒ alternatives: the case "a_{s,s−1}⋯a_{s−r+1,s−r} = 0 ⇒ scheme with s−1−r stages"
   needs Lemma 3.4 with l = r **and** deletion of the last stage (zero weight b^{(r)}_{s−r}).
4. V_1, V_2 low rank: Butcher's one-line conclusions are right but each hides an extra
   contradiction branch (d^{(r−1)}_{r+1} = 0, resp. a vanishing product needing Lemma 3.5 with
   l = r plus a first-stage deletion), see the table in §2.4.
5. V_3: c^j is correct; the j > q+1 line must be replaced (§2.6). (The supervisor's correction to
   [R]'s NOTE 8, that row k = 1 of that line uses stage 3, is consistent with the scan p. 314.)
6. §5: D(0) is needed for all p ≥ 5, not only p = 5; proof in §4.4.
7. NOTE 11 (Lemma 5.1 reduction), NOTE 12 (hypothesis of Thm 4.3), NOTE 13 (s < p+n by padding):
   closed in §4.
8. Generalized schemes may be taken with m ∈ ℕ (m = 0 allowed); this only strengthens statements.

---

## 8. Lean lemma list and work packages

New files under `RKBound/Gen/` (proposed). Existing API used: `Tab`, `Vec`, `Word`, `mulA`,
`nodes`, `act`, `wvec`, `wvec_zero`, `dot`, `lam`, `catMom`, `catMom_succ_div`, `catMom_sub`,
`peelB`, `dot_mulA`, `cut`, `dot_cut`, `IsG.pad`, `Cat`, `CaterpillarOrder.cat`,
`mCaterpillarOrder_iff`. Sizes are rough guesses (Lean lines).

### WP0 — statements (one agent, first; ~120 lines) `Gen/Defs.lean`
Definitions of §1.3 (`mulCv`, `actG`, `lamG`, `GOrd`, `GenOrder`, `Degen`, `AllDegen`, `NoGen`),
`bPow`, `u`, and **sorried statements** of every theorem below, so the other packages can proceed
in parallel against fixed signatures.

### WP1 — basic calculus of `actG` (~200) `Gen/Basic.lean`
1. `act_eq_actG : act a w v = actG a (nodes a) w v`.
2. `actG_add`, `actG_smul`, `actG_sum` (linearity in v); `actG_append : actG a c (w ++ w') v = actG a c w (actG a c w' v)`.
3. `actG_congr` (locality): agreement of c, v on `j ≤ i` and of a on `j' < i' ≤ i` ⇒ equal at i.
4. `actG_vanish`: v = 0 below k ⇒ `actG a c w v` = 0 below k + (count A w); `mulA_iter_vanish`.
5. `mulA_iter_lead`: v = 0 below k ⇒ `(mulA a)^[t] v (k+t) = (∏ u < t, a (k+u+1) (k+u)) * v k`.
6. `bPow_vanish`, `bPow_lead`: `bPow l j = 0` for `N-1-l < j`, `bPow l (N-1-l) = b (N-1) * ∏ …`.
7. `lamG_one : lamG 1 w = lam w`; `lamG_append_A : lamG m (w ++ [A]) = lamG (m+1) w`;
   `lamG_append_C : lamG m (w ++ [C]) = (m+1) * lamG (m+1) w`; `lamG_ne_zero`; `catMom_ne_zero`.
Deps: WP0. Independent of everything else.

### WP2 — reductions (§1.5, §1.6) (~250) `Gen/Reduce.lean`
1. `GOrd.peel` (3.4), `GOrd.shift` (3.5), `GOrd.weight` (3.7), `GOrd.scale` (3.8).
2. `GOrd.dropFirst` (d 0 = 0), `GOrd.dropLast` (b (N-1) = 0), `GOrd.pad` (update c at N).
3. `GOrd.peel_iter` (3.4^l), `GOrd.shift_iter` (3.5^l, with explicit shifted data).
4. `noGen_shift : NoGen K N p → NoGen K (N+l) (p+l)` (Thm 3.6); `noGen_2_4 : NoGen K 2 4`;
   `noGen_succ_succ : 2 ≤ N → NoGen K N (N+2)`.
Deps: WP0, WP1 (statements of WP1 suffice).

### WP3 — bridge (§1.4) (~120) `Gen/Bridge.lean`
1. `toGen` data; `actG_toGen : actG a' c' w c' i = wvec a w (i+1)`.
2. `dot_succ_of_zero : v 0 = 0 → dot s b v = dot (s-1) (b ∘ succ) (v ∘ succ)` (s ≥ 1).
3. `Cat.toGen : Cat n p s a b → GOrd 1 n p (s-1) c' c' a' b'`.
4. (optional) `RTree.InTPrime` and `inTPrime_iff : InTPrime t ↔ IsCat t ∧ t ≠ leaf`.
Deps: WP0, WP1.

### WP4 — degeneracy (§2.1, §2.2) (~150) `Gen/Degen.lean`
1. `noGen_of_allDegen_succ : AllDegen K (N+1) p → NoGen K N p` (Lemma 4.1).
2. `thm42 : AllDegen K N p → NoGen K (N+1) (p+1)`; `thm42_iter : 1 ≤ l → … → NoGen K (N+l) (p+l)`.
Deps: WP2 statements.

### WP5 — Hankel (§3) — **DONE** (commit 38246cc) `Gen/Hankel.lean`
Actual interface (namespace `RK`; `K` any `[Field K] [CharZero K]` unless stated; ι a `Fintype`,
`e : ι → ℕ` injective exponents):
- `integral_beta (b k : ℕ) : ∫ x in (0:ℝ)..1, x^k * (1-x)^b / (b.factorial : ℝ) = (catMom b k : ℝ)`.
- `gram (K) (e : ι → ℕ) (a b : ℕ) : Matrix ι ι K := fun i j => catMom b (e i + e j + a)`
  (any field; `gram_map` relates `gram ℚ` and `gram K`; `gram_posDef` over ℝ).
- `gram_det_ne_zero (e) (he : Function.Injective e) (a b) [DecidableEq ι] : (gram K e a b).det ≠ 0`.
- `gram_vecMul_eq_zero (e) (he) (a b) (α : ι → K)
    (h : ∀ j, ∑ i, α i * (catMom b (e i + e j + a) : K) = 0) : α = 0`;
  `gram_mulVec_eq_zero` likewise with `∀ i, ∑ j, (catMom b (e i + e j + a) : K) * α j = 0`.
- Hankel case e = `Fin.val`: `hankQ (a b q : ℕ) : Matrix (Fin q) (Fin q) ℚ := fun i j =>
  catMom b (i + j + a)` (`hankQ_eq_gram`, `hankQ_posDef`, `hankQ_det_ne_zero` over ℚ);
  `hank_vecMul_injective (a b q) (α : Fin q → K)
    (h : ∀ j : Fin q, ∑ i : Fin q, α i * (catMom b (i + j + a) : K) = 0) : α = 0`;
  `hank_mulVec_injective` likewise for columns.
There is no separate unscaled `hank` over K; over K use `gram K (fun i : Fin q => (i : ℕ)) a b`
(definitionally `catMom b (i + j + a)`), which is the image of `hankQ a b q` under `gram_map`.

### WP6 — abstract linear algebra — **DONE** (commit 38246cc) `Gen/Rank.lean`
Actual interface (namespace `RK`, any field `K`, no characteristic assumption). Rows of U are
split as `u₀ : Fin q → _ → K` (first q) and `u₁ : Fin r → _ → K` (last r); columns of V as
`v₀ : Fin q → _`, `v₁ : Fin r → _`. Pairings are `∑ k, x k * y k`.
- `rank_dichotomy {κ} [Fintype κ] {q r e} u₀ u₁ v₀ v₁ (H : Matrix (Fin q) (Fin q) K)
    (hdet : H.det ≠ 0) (hH : ∀ i j, ∑ k, u₀ i k * v₀ j k = H i j)
    (h01 : ∀ i t, ∑ k, u₀ i k * v₁ t k = 0) (h10 : ∀ t j, ∑ k, u₁ t k * v₀ j k = 0)
    (hZ : (Matrix.of fun t t' => ∑ k, u₁ t k * v₁ t' k).rank ≤ e)
    (hcount : Fintype.card κ + q + e < 2 * (q + r)) :
    (∃ α, α ≠ 0 ∧ ∑ t, α t • u₁ t = 0) ∨ (∃ β, β ≠ 0 ∧ ∑ t, β t • v₁ t = 0)`.
  Variants: `rank_dichotomy_rows` (rows of Z outside a finset of card ≤ e vanish),
  `rank_dichotomy_lastRows` (hZ : `∀ t t', (t : ℕ) + e < r → ∑ k, u₁ t k * v₁ t' k = 0`),
  `rank_dichotomy_finset` (vectors on any type ι, sums over `S : Finset ι`, count
  `S.card + q + e < 2 * (q + r)`, conclusion `∀ k ∈ S, ∑ t, α t * u₁ t k = 0` resp. for v₁).
- **`rank_dichotomy_finset_lastRows`** = finset version with the `t + e < r` hypothesis; this is
  the form intended for WP8.
- `staircase {ι κ} [Fintype ι] [LinearOrder ι] (w : ι → κ → K) (π : ι → κ)
    (htri : ∀ t t', t < t' → w t' (π t) = 0) (α) (hα : α ≠ 0)
    (hvan : ∀ t, ∑ t', α t' * w t' (π t) = 0) :
    ∃ t, α t ≠ 0 ∧ (∀ t', t' < t → α t' = 0) ∧ w t (π t) = 0`.
  It returns the **first** index t with α t ≠ 0, whose pivot value vanishes; only vanishing at
  the pivot positions is used. Also `staircase_of_sum_eq_zero` (from `∑ t, α t • w t = 0`),
  `staircase_linearIndependent` (nonzero pivots ⇒ independent),
  `staircase_mono` (`StrictMono π`, `w t k = 0` for `k < π t`: columns A^tδ d, A^tε d) and
  `staircase_anti` (`StrictAnti π`, `w t k = 0` for `π t < k`: rows b^T βA^t, b^T γA^t).

**How WP8/WP9 instantiate them.**
- Stage sets: `S : Finset ℕ`, `S = range (N-1)` (pair 1), `(range N).erase 0` or the image of
  `range (N-1)` under `succ` (pair 2), `(range N).erase 1` (pair 3, not an interval). Use
  `rank_dichotomy_finset_lastRows`; `S.card = N - 1` in all three cases, and `hcount` is the
  index fact `N − 1 + q + e < 2(q+r)` of §2.3.
- `H`: the upper-left block is a nonzero rational multiple of the Hankel matrix,
  H1 = (1/m!) • hank(m, n+1), H2 = (1/(m+1)!) • hank(m+1, n), H3 = (1/m!) • hank(m+1, n), with
  hank(a,b) := `gram K (fun i : Fin q => (i : ℕ)) a b` (the image of `hankQ a b q`). `hdet` follows
  from `gram_det_ne_zero` and `Matrix.det_smul` (factorials are nonzero in char 0). Alternatively
  scale the rows u₀ by the factorial so that H is exactly the `gram` matrix.
- `e := (2*r + 3) - p` (truncated ℕ subtraction), so e ≤ 1; `hZ` is the WP7 lower-right lemma for
  rows t with `t + e < r`, i.e. t < p−3−r.
- From the conclusion: case α gives `∀ k ∈ S, ∑ t, α t * u₁ t k = 0`; apply `staircase_anti`
  (rows) with pivots inside S (table in §2.4), so `hvan` is the conclusion at `k = π t`. Case β
  likewise with `staircase_mono` (columns). For pair 3's columns the pivots 0, 2, 3, …, r are not
  `t ↦ t + c` for one c; give π explicitly (`π 0 = 0`, `π t = t + 1` for t ≥ 1; strictly
  monotone).
- **Separate step for WP8:** `staircase` gives that the pivot value at the first index t with
  α t ≠ 0 vanishes. The tables in §2.4 use the vanishing of the **last** product (t = r−1). Derive
  it with a lemma "pivot (t+1) = pivot t · (further factor)", so pivot t = 0 ⇒ pivot (r−1) = 0
  (by induction on r−1−t).

### WP7 — pairings and products (§2.4) (~250) `Gen/Pairing.lean`
1. Row functionals as word combinations: `rowVec X k := ∑ coeff * dot N b (actG a c X (Pi.single k 1))`;
   `pairing : ∑ k ∈ range N, rowVec X k * v k = (b^T X v)` (linearity + locality).
   The pairing lemmas must be stated over an **arbitrary** `S : Finset ℕ` of stages (sum over
   `k ∈ S`, with the vectors vanishing on `range N \ S`), not only over intervals: pair 3 uses
   S = `(range N).erase 1`, which is not an interval. This matches
   `rank_dichotomy_finset_lastRows` (WP6).
2. Annihilation: `beta_zero`, `gamma_zero`, `delta_zero`, `eps_zero` (length bounds as hypotheses).
3. Block evaluations for pairs 1-3: upper-left = scalar • Hankel (scalars 1/m!, 1/(m+1)!,
   1/m! for pairs 1, 2, 3), off-diagonal = 0, lower-right entry (t, t') = 0 for `t + t' + 5 ≤ p`.
   For pairs 1, 2 and for pair 3 with t' ≥ 1 (column A^{t'+1}δ) the words in entry (t,t') have
   length ≤ 3+t+t'. Pair 3's column t' = 0 is Cδ, not of the form A^{·}δ, so it needs its own
   case: with row γA^t (length t+1) its words have length ≤ t+3. Since t+3 ≤ 3+t+t', the same
   hypothesis `t + t' + 5 ≤ p` covers it, but the lemma must treat the Cδ column explicitly.
   WP8 uses this only for rows with `t + e < r`, e = (2r+3) − p (truncated); these satisfy
   `t + t' + 5 ≤ p` for all t' < r.
4. Omitted-stage lemmas: pair 1 rows vanish at N−1, pair 2 columns at 0, pair 3 columns at 1 if
   `c 1 = 0`.
Deps: WP1, WP0.

### WP8 — pivots and alternatives (§2.4 tables) (~250) `Gen/Pivot.lean`
1. Pivot vanishing/value lemmas for the six families (table in §2.4).
2. `pair1`, `pair2`, `pair3` (combining WP6 with the pivots and the reductions).
Deps: WP1, WP2, WP4, WP7 (statements); WP5, WP6 done (interfaces and instantiation above).

### WP9 — Theorem 4.3 (~200) `Gen/Thm43.lean`
1. `thm43_index` (all `omega` facts of §2.3).
2. `case_i`, `case_ii` (§2.5); `thm43` (assembly).
Deps: WP2, WP4, WP8.

### WP10 — Section 5 and export (~200) `Gen/Butcher1975.lean`
1. `u_zero..u_three` (5, 7, 11, 17), `u_ge`, `lemma51`, `lemma52` (`omega`).
2. `D_zero : ∀ p, 5 ≤ p → AllDegen K (p-1) p`; `D_succ`; `D_all : ∀ n p, u n ≤ p → AllDegen K (p+n-1) p`.
3. `butcher1975 : Cat 0 p s a b → u n ≤ p → p + n < s`; `butcher1975_cat` (CaterpillarOrder);
   matrix version; examples over ℝ and ℂ (p = 5, 6, 7 ⇒ s ≥ 6, 7, 9).
Deps: WP2 (`noGen_succ_succ` for `D_zero`, `GOrd.dropFirst` for the final step in §4.5), WP3,
WP4, WP9.

**Parallelism.** WP5 and WP6 are done. After WP0: WP1; then WP2, WP3, WP7; then WP4, WP8; then WP9,
WP10. WP8 is the most index-heavy (the pivot formulas
must be stated with care about truncated subtraction; prefer hypotheses like `N = M + r + 2`
over `N - 2 - r`).
