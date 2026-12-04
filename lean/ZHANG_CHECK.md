# Check of D. K. Zhang's Lean stage bounds (Lean formalizer, 2026-12-04)

Repository `github.com/dzhang314/RKResearch`, cloned on the workstation to
`~/rk_lean_ext/RKResearch` (user's approval, 2026-12-04), checked out at
**`d325941d905e530e22816382d7b6d726466a42ed`** (the commit archived by Palomar; the GitHub `main` head
at the time of cloning was `c06e9d7c26dcac287e955a1526306326a11c5e73`). Not modified. Toolchain
installed with elan under `~/.elan` (Lean 4.36.0, commit 611c117); Mathlib `fc4f59e` from the Mathlib
cache (`lake exe cache get`). All jobs on CPUs 30-39 (`taskset`), `systemd-run --user --scope -p
MemoryMax=32G -p MemorySwapMax=0`, `nohup setsid`; logs in `~/rk_lean_ext/`.

## 1. Order eleven: `ai-generated/palomar/erk11` (Palomar PALOMAR-2026-12-04-000027)

* `lake build +Challenge:olean +Solution:olean`: **success**, 5485 jobs, wall time 2 min 58 s with 10
  threads, largest single process 2.36 GB resident (`erk11_build.log`). The only `sorry` warnings are
  the two in `Challenge.lean` (statement file, by design).
* Statements: `Challenge.lean` and `Solution.lean` printed with `set_option pp.all true` (theorem types
  and the definitions `HasOrder`, `ERK`, `Φ`, `factorial`, `forestFactorial`, `order`): **identical**
  (diff empty except the axiom lines), `checks/erk11_{Challenge,Solution}.out`.
* `#print axioms`: `erk_order_eleven_lower` and `erk_order_eleven_attained` depend on
  `[propext, Classical.choice, Quot.sound]` only.
* `lake comparator --config comparator.json`: **not run**. Bubblewrap is installed, but the sandbox
  fails on the workstation (`bwrap: setting up uid map: Permission denied`; unprivileged user
  namespaces are restricted). The comparator's `--inadvisably-no-sandbox` mode was refused by the
  agent's permission system; it needs the user's decision. The pp.all diff above covers the
  statement-equality part of the comparator; the kernel replay is covered by the next item.
* `leanchecker` (kernel replay) on all 562 modules of the package plus `Challenge`: see the end of
  this file.
* Source scan of the package (`*.lean`, outside `.lake`): no `native_decide`, `axiom`,
  `implemented_by`, `@[extern]`, `@[csimp]`, `unsafe`, `opaque`, `ofReduceBool`, `debug.skipKernelTC`,
  and no `elab`/`macro`/`syntax`/`run_cmd`. Arithmetic certificates use `decide +kernel` (kernel
  evaluation, trusted) in 328 files.

Statement (Challenge.lean): for every `s`, `A : Matrix (Fin s) (Fin s) ℝ`, `b : Fin s → ℝ` with
`ERK A` (`∀ i j, i ≤ j → A i j = 0`) and `HasOrder 11 A b`
(`∀ t, t.order ≤ 11 → (t.factorial : ℝ) * (b ⬝ᵥ Φ t A) = 1`, trees as ordered binary
`leaf | butcherProduct base branch`, `Φ (base ◂ branch) = Φ base * (A *ᵥ Φ branch)`,
`factorial` = γ), `17 ≤ s`; and there exist a 17-stage `A`, `b` with `ERK A ∧ HasOrder 11 A b ∧ ¬ HasOrder 12 A b`.
These are the standard rooted-tree conditions (I read the definitions; they agree with Butcher's γ and Φ).

## 2. Order nine: `RKCert.ERKOrderNineOrderedComplete` (`ai-generated/lean`)

* `lake build RKCert.ERKOrderNineOrderedComplete`: **success**, 4659 jobs, wall time 3 min 9 s, largest
  process 4.94 GB (`rkcert_build.log`).
* `AuditERKOrderNineOrdered.lean`: all eleven `#print axioms` give `[propext, Classical.choice, Quot.sound]`,
  including `RKCert.Paired.explicit_order_nine_at_least_thirteen` and `RKCert.Paired.order9_one_off_impossible`.
* Exact statement:
  `RKCert.Paired.explicit_order_nine_at_least_thirteen : ∀ {K : Type u_1} [Field K] [LinearOrder K]
  [IsStrictOrderedRing K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K},
  RKCert.StrictLower A → RKCert.HasTreeOrderAtLeast A b 9 → 13 ≤ s`, with
  `StrictLower A := ∀ i j, i.val ≤ j.val → A i j = 0` and
  `HasTreeOrderAtLeast A b p := ∀ t : RKCert.Tree, t.order ≤ p → (t.density : K) * weight A b t = 1`;
  `Tree := leaf | attach c r` (attach `c` as a child of the root of `r`), `order` = number of vertices,
  `density` = γ (|t| times the product of the children's γ), `weight A b t = ∑ i, b i * stageWeight A t i`,
  `stageWeight (attach c r) i = (∑ j, A i j * stageWeight c j) * stageWeight r i`. These are the standard
  conditions, and the hypotheses are exactly those the README states: ordered field, explicitness, all
  tree conditions through order 9; no other assumptions. It applies to `ℝ`.
* A second theorem with the same short name exists in another namespace
  (`RKResearch.Certified.Graded.MultiOff.explicit_order_nine_at_least_thirteen`,
  `RKCert/ReviewedNative/OrderNineExplicitThirteen.lean`); not built or checked here.
* Source scan of `ai-generated/lean/RKCert`: no `sorry`, `axiom`, `implemented_by`, `@[extern]`,
  `ofReduceBool`; `native_decide` occurs in one file (`ReviewedNative/ERK11LiveTripleEightClockGate.lean`),
  which is not in the cone of this theorem (`#print axioms` would show `Lean.ofReduceBool`); two tactic
  `macro`s (`ReviewedNative/ERK8PaidArithmetic.lean`), harmless for kernel checking.

## 3. The 17-stage witness

Exact form (`Material.lean`, `Sharper.lean`, `Tableau.lean`): every coefficient is a value of a rational
straight-line program (operations +, −, ×, inverse, rational literals) evaluated at `rootPoint ∈ ℝ^8`, the
unique real root of eight rational equations in the sup-norm ball of radius 2^-90 about a 192-bit
rational center (existence and uniqueness by a Banach fixed-point argument checked in Lean). So the
coefficients are real algebraic numbers, given implicitly; no closed form or field is given. Decimal values
with stated absolute error < 1e-35 are in `ai-generated/research/erk11-seventeen-double-real/tableau.json`
(the README there and in `erk11-seventeen-native-physical-bound` say it is the same method). Copied to
`search/solutions/s17_p11_zhang_rkresearch.txt`. Check here (`search/rkfast.py`, mpmath 40 digits):
max |γ(t) b^TΦ(t) − 1| over the 3047 trees of order ≤ 11 is 1.5e-31; float64 (`rkjit`) 2.4e-11; the order-12
residual is O(10). Structure: 124 of 136 strict entries nonzero, 5 zero weights, max |coefficient| 92.4,
nodes c in [0, 1] with repeated values (c_4 = c_5 = 0.7727…, c_6 = c_7 = 1/3, c_13 = c_14 = 0.6609…,
c_15 = 1/2, c_17 = 1).

## 4. Kernel replay (`leanchecker`) of the erk11 package

First run (all 562 package modules plus `Challenge`, non-verbose, default 8 MB stack): **crashed with
SIGSEGV (exit status 139) after 61 min, 9.0 GB resident**, with no message (`erk11_leanchecker.log`). This
is not a rejection by the kernel (that would print an error); a stack overflow in the replay of deep terms
is the likely cause, not checked. Rerun started 2026-12-04 ~17:58 +03 with `ulimit -s unlimited` and
`--verbose` (shows the module reached): workstation PID 3718991 (`~/rk_lean_ext/run_leanchecker2.pid`),
log `~/rk_lean_ext/erk11_leanchecker2.log`, status line in `~/rk_lean_ext/run_leanchecker2.log`.
Note: `lake build` already type-checks every declaration with the kernel; leanchecker is an extra replay.
