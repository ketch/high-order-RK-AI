# att11: the fewest stages at order 11 is 17, in Lean (2026-12-18)

Brief: `brief_att11.md`.

## Result

* [P] `RKShort.Attain.least11 : Least11Statement` (`IsLeast (RealStages 11) 17`);
  `#print axioms RKShort.Attain.least11` and `#print axioms RKZhang11.att11_bridge`:
  `[propext, Classical.choice, Quot.sound]`. No `sorry`, `axiom`, `native_decide`, `implemented_by`, `ofReduceBool` in
  the new files. The attainment half rests on Zhang's package as built by Lake (his proof, checked earlier in
  `lean/ZHANG_CHECK.md` Section 1; it uses `decide +kernel` certificates).
* Build: `lake build RKZhang11` (workstation copy with the patch below), EXIT=0. First build, including Zhang's
  562 modules from scratch: about 8 min wall on 8 cores [N]; afterwards our three modules take about 3 s each.
  `lake build RKShort` with the patch: "Build completed successfully", EXIT=0 (no change to that target).
* Nothing remains open for the goal of the brief. Possible follow-ups: the converse bridge (not needed); a
  `leanchecker` replay of the joint environment.

## Statement

`RKShort.Attain.Least11Statement : Prop := IsLeast (RealStages 11) 17` (`RKShort/Attain/Spec11.lean`, `RealStages` from
`Spec.lean`), proved as `RKShort.Attain.least11` (`RKZhang11/Main11.lean`).

* Lower half: `RKShort.classical_higher_odd` with `p = 2q + 1 = 11`, `q = 5` (gives `25 ≤ s + 8`), applied to
  `RK.MHasOrder.mCaterpillarOrder`.
* Attainment: D. K. Zhang's `erk_order_eleven_attained` (module `Solution` of the Lake package `erk11_certificate`:
  github.com/dzhang314/RKResearch, commit d325941d905e530e22816382d7b6d726466a42ed, folder `ai-generated/palomar/erk11`,
  Apache-2.0): `∃ A b, ERK A ∧ HasOrder 11 A b ∧ ¬ HasOrder 12 A b` for a real 17-stage tableau.
* Bridge (`RKZhang11/Bridge.lean`, `RKZhang11.att11_bridge`, over any field and any `p`): Zhang's
  `ERK A ∧ HasOrder p A b` implies `RK.StrictLower A ∧ RK.MHasOrder A b p`. Our tree `node [t₁, …, t_k]` maps to
  `((leaf ◂ t_k') ◂ ⋯) ◂ t₁'` (`att11_toZ`, `att11_toZL`, mutual structural recursion); the map preserves the number
  of vertices (`att11_order`), γ (`att11_gamma`, Zhang's `factorial`) and Φ (`att11_phi`, Zhang's `Φ` vs `RK.mEw`).
  Only this direction is proved (it is the one needed).

## How Zhang's code is used: Lake `require` (option (a))

* Module closure: `Solution` imports 562 modules of Zhang's package (3.3 MB of source); `ActualExact17` (the
  attainment part alone) still 461 modules (2.7 MB). Above the 2 MB limit for copying, so no files are copied
  (no `THIRD_PARTY.md` line needed).
* Name clashes: Zhang's modules are top-level (`Tableau`, `Solution`, `RKCert.*`, `RKResearch.*`, ...), ours are under
  `RKBound.`, `RKShort.`, `RKGen.`, `RKZhang11.`; his namespaces (`RKResearch`, `ERKPhysical`, `ERKShort`, ...) do not
  meet ours (`RK`, `RKShort`, `RKGen`, ...). The joint build found no clash.
* One Mathlib: Zhang's package requires Mathlib at fc4f59e, the commit of our `v4.36.0` pin; Lake uses the root's
  Mathlib (no second copy was fetched).
* Proposed change to `lean/lakefile.toml` and `lean/lake-manifest.json` (not made in the repository; made only in the
  workstation copy): `lean/notes/short/att11/att11_lake.patch` (`git apply` it from the repository root; checked
  with `git apply --check`, and a build with the patched manifest as written passes). The `lakefile.toml` part:

```toml
# D. K. Zhang, RKResearch (Apache-2.0): the Palomar proof that order 11 needs and attains 17 stages
# (ai-generated/palomar/erk11, theorem erk_order_eleven_attained). Used only by the library RKZhang11.
[[require]]
name = "erk11_certificate"
git = "https://github.com/dzhang314/RKResearch"
rev = "d325941d905e530e22816382d7b6d726466a42ed"
subDir = "ai-generated/palomar/erk11"

# Order 11: attainment from Zhang's theorem and the lower bound classical_higher_odd (started 2026-12-18).
[[lean_lib]]
name = "RKZhang11"
```

  and in `lean/lake-manifest.json` one new package entry (url as above, `"type": "git"`,
  `"subDir": "ai-generated/palomar/erk11"`, `"scope": ""`, `"rev"` and `"inputRev"` the commit,
  `"name": "erk11_certificate"`, `"manifestFile": "lake-manifest.json"`, `"inherited": false`,
  `"configFile": "lakefile.toml"`). Lake refuses to build with the require but without the manifest entry and asks for
  `lake update erk11_certificate`; I wrote the entry by hand instead, because `lake update` may run Mathlib's
  post-update hook (cache) inside the hard-linked `.lake/packages`. With the entry, the first `lake build` clones the
  repository (about 170 MB of git history) into `.lake/packages/erk11_certificate`.
* Once the patch is committed, every Lake command in every copy needs the package: the first one clones it
  (about 170 MB of git history; 0.9 GB with Zhang's build) into `.lake/packages/erk11_certificate`. A built copy of
  the package is in the workstation folder `rk_short_att11/.lake/packages/erk11_certificate` (can be copied into
  `rk_short_main/.lake/packages/` to skip the clone and the 8-minute build).
* `lake build RKShort` is unchanged (the new modules are not imported by `RKShort.lean`; `Spec11.lean` imports only
  `Spec.lean`). Build the order-11 result with `lake build RKZhang11`.

## Files

* `lean/RKShort/Attain/Spec11.lean` (statement), `lean/RKZhang11.lean` (library root), `lean/RKZhang11/Bridge.lean`,
  `lean/RKZhang11/Main11.lean`, `lean/notes/short/att11/att11_lake.patch`, this file.

## How to resume / rebuild

Apply the patch, then on the workstation (in a copy with the patch): `~/dh_lean/bin/check.sh <copy> RKZhang11 <cores>`
under `systemd-run --user --scope -p MemoryMax=48G -p MemorySwapMax=0`; the axioms with a file containing
`import RKZhang11.Main11` and `#print axioms RKShort.Attain.least11`.
