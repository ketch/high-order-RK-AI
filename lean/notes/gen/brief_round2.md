# Brief: RKGen round 2 — proofs of M1 (`gL_linear_single`) and M2 (`general_exact`)

Rules: `lean/notes/gen/COMMON.md`. Read `GENERAL_PLAN.md` (§7: M1 is `gL_linear_single` only; `gL_linear_joined` is
deferred — do not prove it), `STATE.md`, `CHECK-round1.md` (independent check; required changes R1–R3), and the
blueprint of your part (`linear_blueprint.md` or `nonlinear_blueprint.md`).

## Frozen

Every non-private declaration in `lean/RKGen/*.lean` as it is now (statements and definitions), plus `Spec.lean`,
`NgenTable.lean`, `Count.lean`, `Field.lean`, `Small/*`. Proof bodies are yours to fill. New public lemmas may be added
in your own files. If a frozen statement is false or unprovable as written, stop and report it; do not change it.
Exceptions, decided by the supervisor: R1 (part rows adds two lemmas to `Rows.lean`), R2 (part nl may fix the docstring
of `gN_predictor_frontC`), R3 (part pipe1 may remove the unused `K'`, `hfK` of `gL_front_first` and update its callers).

## Parts (one agent each; own only these files; helper prefix in brackets)

| part | files | prefix | notes |
|---|---|---|---|
| rows | `Rows.lean`, `Lemma3.lean` | `gR_` | R1: add the two "row times letter" lemmas for `gL_LinRow` (`rA` has order j−1 with ν∘J; `r(I−C)` has order j−1 with ν((1−t)·)), public, names `gL_LinRow_mulA`, `gL_LinRow_mulIC` (adjust the exact signature to what `Endpoint.lean` needs; tell the supervisor) |
| pipe1 | `PipeIndex.lean`, `Layer.lean` | `gP_` | R3 |
| pipe2 | `Pipeline.lean`, `Join.lean` (only what `gL_linear_single` needs; leave `gL_linear_joined` with its `sorry`) | `gQ_` | |
| nl | `Series.lean`, `NonlinRows.lean`, `Dense.lean` | `gS_` | R2 |
| endpt | `Endpoint.lean` (split into `Endpoint*.lean` if long) | `gE_` | until rows announces R1, use `sorry`'d stand-ins with your prefix |

All parts work in parallel against the frozen statements of the other files (their proofs may still be `sorry`).
Before compiling, rsync the whole current `lean/RKGen/` tree and `lean/RKGen.lean` into your copy once, then only your own
files; build the modules you import with `lake build RKGen.<Module>` first.

## Process

* Work in your copy (`~/rk_gen_<part>`), cores in your prompt; `check.sh` only (all runs should stay well below 30 GB).
* After about 6 failed compile cycles on one goal, split the lemma; if still stuck, report where (file, lemma, goal).
* If you find that a step of PROOF.md needs more than the blueprint says (a gap), report it to the supervisor at once
  (SendMessage to "main") and continue elsewhere.
* At the end: no `sorry` in your files (except `gL_linear_joined`), `#print axioms` of every public theorem in your files
  (state which `sorryAx` come from other parts still in progress), scratch files deleted, final message under 250 words.
