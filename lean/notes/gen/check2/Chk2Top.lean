import RKGen
/-!
Independent check of RKGen round 2, items 3 and 6 (scratch file; compile with `lake env lean` in a built copy).

1. The top theorems are typed by their frozen statement definitions (constant types compared syntactically and by
   `rfl`), and the statement definitions unfold by `rfl` to the text of GENERAL_PLAN.md Section 1.
2. `#print axioms` of the six top theorems.
3. For each top theorem, the constants of module `RKGen.Join` in its dependency closure (traversal through project
   modules only; Mathlib/core constants cannot depend on project modules).
4. `collectAxioms` over every constant of the `RKGen.*` modules: list those with an axiom other than propext,
   Classical.choice, Quot.sound.
5. Hypotheses (binders of Prop type, including instance binders) of public theorems of `RKGen.*` that do not occur
   in the proof term (after the lambda prefix of the value) nor in the types of later binders or the conclusion.
-/

open Lean Meta Elab Command RKGen

/-! ## 1. Statements -/

example : GeneralExactStatement = ∀ p : ℕ, 3 ≤ p → Ngen p ∈ RatStages p := rfl
example : NgenLeStatement = ∀ p : ℕ, 3 ≤ p → (Ngen p : ℝ) ≤ 2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p := rfl
example : GeneralBoundStatement =
    ∀ p : ℕ, 3 ≤ p → ∃ s ∈ RatStages p, (s : ℝ) ≤ 2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p := rfl
example : GeneralBoundFloorStatement =
    ∀ p : ℕ, 3 ≤ p → ∃ s ∈ RatStages p, s ≤ ⌊2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p⌋₊ := rfl
example : GeneralBoundFieldStatement = ∀ (K : Type) [Field K] [CharZero K], ∀ p : ℕ, 3 ≤ p →
    ∃ s ∈ Stages K p, s ≤ ⌊2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p⌋₊ := rfl
example (p : ℕ) : RatStages p =
    {s | ∃ (M : Matrix (Fin s) (Fin s) ℚ) (b : Fin s → ℚ), RK.StrictLower M ∧ RK.MHasOrder M b p} := rfl

example : GeneralExactStatement := general_exact
example : NgenLeStatement := Ngen_le
example : GeneralBoundStatement := general_bound
example : GeneralBoundFloorStatement := general_bound_floor
example : GeneralBoundFieldStatement := general_bound_field
example {K : Type*} [Field K] [CharZero K] (k : ℕ) :
    ∃ (M : Matrix (Fin (1 + (Delta 0 k + tauCnt 0 k))) (Fin (1 + (Delta 0 k + tauCnt 0 k))) K)
      (b : Fin (1 + (Delta 0 k + tauCnt 0 k)) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (k + 1) := gL_linear_single k

#eval show CommandElabM Unit from do
  let env ← getEnv
  for (c, s) in [(``general_exact, ``GeneralExactStatement), (``Ngen_le, ``NgenLeStatement),
      (``general_bound, ``GeneralBoundStatement), (``general_bound_floor, ``GeneralBoundFloorStatement),
      (``general_bound_field, ``GeneralBoundFieldStatement)] do
    let some ci := env.find? c | logError m!"missing {c}"
    logInfo m!"type of {c} is syntactically the constant {s}: {ci.type == mkConst s}"

/-! ## 2. Axioms -/

#print axioms general_exact
#print axioms general_bound
#print axioms general_bound_floor
#print axioms general_bound_field
#print axioms Ngen_le
#print axioms gL_linear_single

/-! ## 3. Dependencies on `RKGen.Join` -/

def chk2InProject (env : Environment) (n : Name) : Bool :=
  match env.getModuleIdxFor? n with
  | some i =>
    let m := env.header.moduleNames[i.toNat]!
    (`RKGen).isPrefixOf m || (`RKBound).isPrefixOf m || (`RKShort).isPrefixOf m
  | none => true

partial def chk2Closure (env : Environment) (start : Name) : NameSet := Id.run do
  let mut seen : NameSet := {}
  let mut todo : Array Name := #[start]
  while h : todo.size > 0 do
    let n := todo.back
    todo := todo.pop
    if seen.contains n then continue
    seen := seen.insert n
    if !chk2InProject env n then continue
    if let some ci := env.find? n then
      for m in ci.getUsedConstantsAsSet.toList do
        if !seen.contains m then todo := todo.push m
  return seen

def chk2ModOf (env : Environment) (n : Name) : Name :=
  match env.getModuleIdxFor? n with
  | some i => env.header.moduleNames[i.toNat]!
  | none => `current

#eval show CommandElabM Unit from do
  let env ← getEnv
  for c in [``general_exact, ``general_bound, ``general_bound_floor, ``general_bound_field, ``Ngen_le,
      ``gL_linear_single] do
    let cl := chk2Closure env c
    let joinDeps := cl.toList.filter fun n => chk2ModOf env n == `RKGen.Join
    let deferred := [``gL_rescale, ``gL_join, ``gL_join_ordinary, ``gL_linear_joined].filter cl.contains
    let mods := (cl.toList.filter fun n => (`RKGen).isPrefixOf (chk2ModOf env n)).map (chk2ModOf env)
    let modset := mods.foldl (fun (s : NameSet) m => s.insert m) {}
    logInfo m!"{c}: closure {cl.size} constants; RKGen.Join constants used: {joinDeps}; deferred lemmas used: {deferred}; RKGen modules used: {modset.toList}"

/-! ## 4. Axioms of every constant of `RKGen.*` -/

#eval show CommandElabM Unit from do
  let env ← getEnv
  let std : List Name := [``propext, ``Classical.choice, ``Quot.sound]
  let mut count : Nat := 0
  let mut bad : Array (Name × Array Name) := #[]
  for (n, _) in env.constants.toList do
    let m := chk2ModOf env n
    if !(`RKGen).isPrefixOf m then continue
    count := count + 1
    let ax ← collectAxioms n
    let nonstd := ax.filter fun a => !std.contains a
    if nonstd.size > 0 then bad := bad.push (n, nonstd)
  logInfo m!"RKGen constants checked: {count}; with nonstandard axioms: {bad.size}: {bad.toList}"

/-! ## 5. Unused hypotheses of public theorems -/

def chk2Unused (ci : ConstantInfo) : MetaM (List Name) := do
  let .thmInfo ti := ci | return []
  forallTelescope ti.type fun xs concl => do
    -- peel as many lambdas of the value as there are binders in the type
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
  for (n, ci) in env.constants.toList do
    let m := chk2ModOf env n
    if !(`RKGen).isPrefixOf m then continue
    if isPrivateName n || n.isInternal then continue
    let u ← liftTermElabM <| chk2Unused ci
    if !u.isEmpty then res := res.push m!"{m} {n}: {u}"
  logInfo m!"public RKGen theorems with unused hypotheses ({res.size}):\n{MessageData.joinSep res.toList "\n"}"
