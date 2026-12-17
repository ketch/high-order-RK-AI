# Independent check of att11: `RKShort.Attain.least11 : IsLeast (RealStages 11) 17` (2026-12-18)

Checked: `lean/RKShort/Attain/Spec11.lean`, `lean/RKZhang11.lean`, `lean/RKZhang11/Bridge.lean`,
`lean/RKZhang11/Main11.lean`, `lean/notes/short/att11/att11_lake.patch`, against the definitions in
`lean/RKShort/Attain/Spec.lean`, `lean/RKBound/Matrix.lean`, `lean/RKBound/Order.lean` and D. K. Zhang's package
(github.com/dzhang314/RKResearch, commit d325941d905e530e22816382d7b6d726466a42ed, folder `ai-generated/palomar/erk11`).

**Verdict: confirmed.** [P] `RKShort.Attain.least11` builds from a fresh copy with Zhang's package fetched by Lake
from GitHub at the pinned commit, depends only on `propext`, `Classical.choice`, `Quot.sound`, and states what it
claims (standard Butcher order conditions, all rooted trees through order 11, real explicit tableaux). One transient
build failure (a thread-creation abort, not a proof error) is described in item 1.

## 1. Build from scratch

* Fresh workstation copy made with `mk_lean_copy.sh` from the main build copy (which has no `erk11_certificate`
  package); the repository's current `lean/` files rsynced in; the patch applied in the copy only (`patch -p2`, both
  hunks clean; `git apply --check` from the repository root also passes). Build: `~/dh_lean/bin/check.sh <copy>
  RKZhang11` on 8 cores under `systemd-run --user --scope -p MemoryMax=48G -p MemorySwapMax=0`.
* Lake cloned `erk11_certificate` itself: `git rev-parse HEAD` in the package = d325941d905e530e22816382d7b6d726466a42ed,
  remote `https://github.com/dzhang314/RKResearch`, working tree clean apart from its `.lake/build`. Not copied from
  the earlier att11 copy: different inode, link count 1. Lake left the patched `lake-manifest.json` unchanged.
* One Mathlib [X]: the copy holds a single `Mathlib.olean` (in `.lake/packages/mathlib`), with the same inode and
  modification time before and after the build; no `.lake/packages` inside Zhang's package; no Mathlib, Batteries or
  Aesop module was rebuilt (none in the logs). Zhang's lakefile pins Mathlib to fc4f59e, the commit of our v4.36.0 pin.
* First run: **failed** after 6 min 51 s wall, in Zhang's module `ClockDecoder`: Lean aborted (exit 134) with
  `failed to create thread: Resource temporarily unavailable`. This is a resource failure of the Lean process, not an
  error in the proof: the identical module built on the rerun without change. The cause is not established [H]: the
  account's thread limits were far from reached when I looked afterwards; possibly a transient condition on the shared
  machine or the per-process `ulimit -v` in `check.sh` together with parallel Lean processes. If it recurs, rerunning
  the build (incremental) is enough.
* Second run (incremental, same command): `Build completed successfully (19479 jobs)`, EXIT=0, 1 min 24 s wall.
  Total about 8 min 15 s wall on 8 cores [N]; largest single process 7.1 GB resident.
* Every one of the 562 modules in the import closure of Zhang's `Solution` was built in this copy from the fetched
  source (the set of built modules equals the computed closure, plus our `RKShort.Attain.Spec11`, `RKZhang11.Bridge`,
  `RKZhang11.Main11`, `RKZhang11`). No `sorry` warning in either log.
* `#print axioms` (file `import RKZhang11`, `lake env lean`):

```
'RKShort.Attain.least11' depends on axioms: [propext, Classical.choice, Quot.sound]
'RKZhang11.att11_bridge' depends on axioms: [propext, Classical.choice, Quot.sound]
'RKShort.Attain.att11_mem' depends on axioms: [propext, Classical.choice, Quot.sound]
'erk_order_eleven_attained' depends on axioms: [propext, Classical.choice, Quot.sound]
```

  and `#check @RKShort.Attain.least11 : RKShort.Attain.Least11Statement`,
  `Least11Statement := IsLeast (RKShort.Attain.RealStages 11) 17`. The workstation copy has been deleted.

## 2. Zhang's package: pinned commit, statement, source scan

* Pinned commit: confirmed above (commit message "Make the ERK11 certificate conform to Palomar intake",
  2026-11-29).
* Statement [X]: after stripping comments, the definitions `FiniteRootedTree`, `rootedSum`, `order`,
  `forestFactorial`, `factorial`, `Φ`, `HasOrder`, `ERK` in `Challenge.lean` agree line by line with those in
  `RKResearch/FiniteRootedTree.lean`, `RKResearch/OrderConditions.lean`, `RKResearch/ERK.lean` (which `Solution`
  imports), with the same `variable` contexts (`[Fintype ι] [CommSemiring R]` for `Φ` and `HasOrder`,
  `[LinearOrder ι] [Zero R]` for `ERK`); the type of `erk_order_eleven_attained` in `Solution.lean` is identical to the
  one in `Challenge.lean`. This agrees with the earlier `pp.all` comparison [Q] (`lean/ZHANG_CHECK.md`, Section 1).
  `Main11.lean` uses the root-level `erk_order_eleven_attained`; no other declaration of that name exists in our
  `lean/` sources.
* Source scan [X] of the 562-module closure of `Solution` (3.26 MB of source; computed by following `import` lines):
  no occurrence (as a word) of `sorry`, `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`, `ofReduceNat`,
  `extern`, `unsafe`, `admit`, `opaque`, `skipKernelTC`, `run_cmd`, `#eval`, `addDecl`, `elab`, `macro`.
  Positive control: the same scan finds the 2 `sorry` in `Challenge.lean` (the only package file outside the closure).
  Certificates use `decide +kernel` (552 lines), which the kernel evaluates. Our new files contain none of these words.

## 3. The bridge and the meaning of the statement

* Our side (`RKBound/Order.lean`, `RKBound/Matrix.lean`) [P by reading]: `RTree = node (List RTree)`;
  `order (node ts) = 1 + Σ order tⱼ`; `gamma (node ts) = order (node ts) · Π gamma tⱼ`;
  `mEw M (node ts) i = Π_j (M *ᵥ mEw M tⱼ) i` (empty product 1);
  `MHasOrder M b p := ∀ t, t.order ≤ p → b ⬝ᵥ mEw M t = 1 / γ(t)`; `StrictLower M := ∀ i j, i ≤ j → M i j = 0`.
  These are Butcher's number of vertices, density γ, stage elementary weights Φᵢ and order conditions
  b·Φ(t) = 1/γ(t). Every rooted tree has a representative `node [...]`, so all rooted trees with at most p vertices
  are covered (each unordered tree appears once per ordering of children, which repeats identical conditions).
* Zhang's side: `leaf | base ◂ branch` (attach `branch` as a new child of the root of `base`);
  `order (base ◂ branch) = order base + order branch`;
  `forestFactorial (base ◂ branch) = forestFactorial base · (order branch · forestFactorial branch)`, so
  `factorial = order · forestFactorial` is γ; `Φ (base ◂ branch) A = Φ base A * (A *ᵥ Φ branch A)`, `Φ leaf = 1`;
  `HasOrder p A b := ∀ t, t.order ≤ p → γ(t) · (b ⬝ᵥ Φ t A) = 1`; `ERK A := ∀ i j, i ≤ j → A i j = 0`. Standard as well.
* The map `att11_toZ (node [t₁,…,t_k]) = ((leaf ◂ t_k') ◂ ⋯) ◂ t₁'` is the obvious one, and the three lemmas
  (`att11_order`, `att11_gamma`/`att11_ffL`, `att11_phi`/`att11_phiL`) are exactly the recursions above;
  Lean checks them. `att11_bridge` instantiates Zhang's `HasOrder p` at the image of each of our trees (same vertex
  count, so `≤ p` transfers), rewrites Φ and γ, and turns `γ · x = 1` into `x = 1/γ` (valid in any field).
  `ERK` gives `StrictLower` directly. So Zhang's `ERK A ∧ HasOrder 11 A b` really gives our
  `StrictLower A ∧ MHasOrder A b 11`. Only this direction is needed and proved; Zhang's extra conjunct
  `¬ HasOrder 12 A b` is discarded (not needed: `RealStages p` means order at least p).
* Non-vacuity: `IsLeast (RealStages 11) 17` contains the membership `17 ∈ RealStages 11`, i.e. the existence of a
  real 17×17 strictly lower triangular `M` and `b` satisfying every order condition with at most 11 vertices; these
  conditions are not trivial (the one-vertex tree alone forces Σ bᵢ = 1, and γ(t) ≥ 1, so `1/γ` is never the
  junk value `1/0`). The lower half is `classical_higher_odd` (caterpillar conditions, which `MHasOrder` implies, give
  `5q ≤ s + 8` at `p = 2q + 1 = 11`, so `17 ≤ s`); the `RealStages` type is over `ℝ` (source of `Spec.lean`).
  `RealStages`, `MHasOrder`, `StrictLower` are the same definitions already used for orders 5–10.

## Remaining trust and minor points

* Trusted: the Lean kernel (including its evaluation of `decide +kernel`), and that Lake fetched the commit named
  by its SHA-1 hash. A `leanchecker` replay of the joint environment was not run (not requested).
* The transient thread-creation abort of the first run (item 1) should be expected occasionally; it did not
  change any result.
* Recommendation: the four Lean files and the patch can be committed. When the patch is committed, every copy's
  first Lake command clones Zhang's repository and the first `lake build RKZhang11` builds its 562 modules
  (about 8 min on 8 cores here), as `att11_notes.md` says.
