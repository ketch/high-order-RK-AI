import RKGen
/-!
Independent check of RKGen round 3, items 2, 3 and 5 (scratch file; compile with `lake env lean` in a built copy).

1. The four joining lemmas, `gJ_core` and `gK_join_ordinary` elaborate against their statements copied verbatim from
   `Join.lean` (frozen text of commit 2317ef43) and `join_core_signatures.md`.
2. `#print axioms` of the four lemmas, `gJ_core`, `gK_join_ordinary`, `gK_beta_ne_zero`, `general_bound_floor`.
3. `collectAxioms` over every constant of the `RKGen.*` modules.
4. Dependency closures: which joining lemmas `gL_linear_joined` uses; that `general_bound_floor` uses nothing of
   `RKGen.Join`, `RKGen.JoinCore`, `RKGen.JoinOrdinary`.
5. Hypotheses (Prop binders) of public theorems of the three joining modules not used by the proof term.
6. The stage counts of `gL_linear_joined` from the Lean definitions `Delta`, `tauCnt` (`#eval`).
-/

open Lean Meta Elab Command RKGen Polynomial Finset

/-! ## 1. Statements (verbatim) -/

section Stmt
variable {K : Type*} [Field K]

example {n : ℕ} (T : RKShort.GTab K n) (hη : ∀ s, T.η s ≠ 0) (p : ℕ) (hT : T.HasOrder p) :
    ∃ (M : Matrix (Fin n) (Fin n) K) (b : Fin n → K), RK.StrictLower M ∧ RK.MCaterpillarOrder M b p :=
  gL_rescale T hη p hT

example [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) :=
  gL_join hN1 hN2 h1 h2

example [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e')
    (hB2 : FrontB gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0 :=
  gL_join_ordinary hN1 hN2 h1 h2 hB2

example [CharZero K] (e e' : ℕ) (he : 1 ≤ e) (he' : 1 ≤ e') :
    ∃ (M : Matrix (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))))
        (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e')))) K)
      (b : Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 2) :=
  gL_linear_joined e e' he he'

example [CharZero K] {N1 N2 e e' : ℕ} {b1 b2 : RK.Tab K} {B Bt : ℕ → ℕ →₀ K}
    (hBS : ∀ d ≤ e, (B d).support ⊆ range N1)
    (hB : ∀ d ≤ e, gL_LinRow b1 (B d) e (Polynomial.lcoeff K d))
    (hBtS : ∀ d ≤ e', (Bt d).support ⊆ range N2)
    (hBt : ∀ d ≤ e', gL_LinRow b2 (Bt d) e' (Polynomial.lcoeff K d))
    (hnode : ∀ v < N1, ∀ σ < N2, RK.nodes b1 v ≠ 1 - RK.nodes b2 (N2 - 1 - σ)) :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧
      (∀ v : Fin N1, T.η (Fin.castAdd N2 v) = 1) ∧
      ∀ σ : Fin N2, T.η (Fin.natAdd N1 σ) =
        ∑ v : Fin N1, gJ_y Bt N2 e' ((X - C (RK.nodes b1 v)) * gJ_phi B N1 e (Pi.single v 1)) σ /
          (1 - RK.nodes b2 (N2 - 1 - σ) - RK.nodes b1 v) :=
  gJ_core hBS hB hBtS hBt hnode

-- the definitions `gJ_phi`, `gJ_y` unfold to the text of `join_core_signatures.md`
example (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (x : Fin N1 → K) :
    gJ_phi B N1 e x = ∑ d ∈ range (e + 1), C (∑ v : Fin N1, B d v * x v) * X ^ d := rfl
example (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (q : K[X]) (σ : ℕ) :
    gJ_y Bt N2 e' q σ = ∑ d ∈ range (e' + 1), RKShort.ang ((1 - X) ^ d * q) * Bt d (N2 - 1 - σ) := rfl
-- `RKShort.ang` is the integral over [0, 1] on monomials
example (m : ℕ) : RKShort.ang ((X : K[X]) ^ m) = ((m : K) + 1)⁻¹ := gK_ang_X_pow m

end Stmt

/-! ## 2. Axioms -/

#print axioms gL_rescale
#print axioms gL_join
#print axioms gL_join_ordinary
#print axioms gL_linear_joined
#print axioms gJ_core
#print axioms gK_join_ordinary
#print axioms gK_beta_ne_zero
#print axioms general_bound_floor

/-! ## 3. Axioms of every constant of `RKGen.*` -/

def chk3ModOf (env : Environment) (n : Name) : Name :=
  match env.getModuleIdxFor? n with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `current

#eval show CommandElabM Unit from do
  let env ← getEnv
  let std : List Name := [``propext, ``Classical.choice, ``Quot.sound]
  let mut count : Nat := 0
  let mut thms : Nat := 0
  let mut bad : Array (Name × Array Name) := #[]
  for (n, ci) in env.constants.toList do
    let m := chk3ModOf env n
    if !(`RKGen).isPrefixOf m then continue
    count := count + 1
    if ci matches .thmInfo _ then thms := thms + 1
    let ax ← collectAxioms n
    let nonstd := ax.filter fun a => !std.contains a
    if nonstd.size > 0 then bad := bad.push (n, nonstd)
  logInfo m!"RKGen constants checked: {count} ({thms} theorems); with nonstandard axioms: {bad.size}: {bad.toList}"

-- positive control for the axiom scan: a local constant that uses `sorryAx` is detected
theorem chk3_ctrl_sorry : (1 : ℕ) = 2 := by sorry
#eval show CommandElabM Unit from do
  let ax ← collectAxioms ``chk3_ctrl_sorry
  logInfo m!"control: axioms of chk3_ctrl_sorry: {ax}"

/-! ## 4. Dependency closures -/

def chk3InProject (env : Environment) (n : Name) : Bool :=
  match env.getModuleIdxFor? n with
  | some i =>
    let m := env.header.moduleNames[i.toNat]!
    (`RKGen).isPrefixOf m || (`RKBound).isPrefixOf m || (`RKShort).isPrefixOf m
  | none => true

partial def chk3Closure (env : Environment) (start : Name) : NameSet := Id.run do
  let mut seen : NameSet := {}
  let mut todo : Array Name := #[start]
  while h : todo.size > 0 do
    let n := todo.back
    todo := todo.pop
    if seen.contains n then continue
    seen := seen.insert n
    if !chk3InProject env n then continue
    if let some ci := env.find? n then
      for m in ci.getUsedConstantsAsSet.toList do
        if !seen.contains m then todo := todo.push m
  return seen

#eval show CommandElabM Unit from do
  let env ← getEnv
  let joinMods : List Name := [`RKGen.Join, `RKGen.JoinCore, `RKGen.JoinOrdinary]
  let named : List Name := [``gL_rescale, ``gL_join, ``gL_join_ordinary, ``gK_join_ordinary, ``gJ_core,
    ``gL_pipeline_tri, ``gL_linear_system, ``gL_linear_single, ``gK_beta_ne_zero, ``gK_cf, ``gK_eta_generic]
  for c in [``gL_linear_joined, ``gL_join_ordinary, ``gL_join, ``general_bound_floor, ``general_exact] do
    let cl := chk3Closure env c
    let used := named.filter fun n => n != c && cl.contains n
    let joinDeps := cl.toList.filter fun n => joinMods.contains (chk3ModOf env n)
    logInfo m!"{c}: closure {cl.size}; named lemmas used: {used}; constants of Join/JoinCore/JoinOrdinary used: {joinDeps.length}"

/-! ## 5. Unused hypotheses of public theorems of the joining modules -/

def chk3Unused (ci : ConstantInfo) : MetaM (List Name) := do
  let .thmInfo ti := ci | return []
  forallTelescope ti.type fun xs concl => do
    let mut v := ti.value
    let mut out : List Name := []
    let mut ys : Array Expr := #[]
    for x in xs do
      match v with
      | .lam _ _ b _ => v := b.instantiate1 x; ys := ys.push x
      | _ => break
    for i in [0:ys.size] do
      let x := ys[i]!
      let d ← x.fvarId!.getDecl
      if !(← isProp d.type) then continue
      let usedLater ← xs[(i+1):].toArray.anyM fun y => do return (← inferType y).containsFVar x.fvarId!
      if v.containsFVar x.fvarId! || usedLater || concl.containsFVar x.fvarId! then continue
      out := out ++ [d.userName]
    return out

#eval show CommandElabM Unit from do
  let env ← getEnv
  let mut res : Array MessageData := #[]
  let mut n0 : Nat := 0
  for (n, ci) in env.constants.toList do
    let m := chk3ModOf env n
    if !([`RKGen.Join, `RKGen.JoinCore, `RKGen.JoinOrdinary].contains m) then continue
    if isPrivateName n || n.isInternal then continue
    if ci matches .thmInfo _ then n0 := n0 + 1
    let u ← liftTermElabM <| chk3Unused ci
    if !u.isEmpty then res := res.push m!"{m} {n}: {u}"
  logInfo m!"public theorems scanned: {n0}; with unused hypotheses ({res.size}):\n{MessageData.joinSep res.toList "\n"}"

/-! ## 6. Stage counts -/

#eval (List.range 8).map fun k => (k, 1 + (Delta 0 k + tauCnt 0 k), 1 + (Delta 0 k + k))
#eval ((List.range 6).map (· + 1)).flatMap fun e => ((List.range 6).map (· + 1)).map fun e' =>
  (e, e', (1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e')))
