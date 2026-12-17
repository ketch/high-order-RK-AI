# Brief: part att9 (attainment, round 2): order 9, Moenius's 13-stage method

First read `lean/notes/short/ATTAIN_PLAN.md` (goal, method, feasibility section for order 9), `lean/notes/short/COMMON.md`
(build and naming rules; the TeX rules do not apply), `lean/notes/short/att_blueprint.md` (checker design, timings,
Moenius estimate) and `lean/notes/short/STATE.md` (attainment sections). Round 1 is committed: read
`lean/RKShort/Attain/{Cert,Arith,Model,Sound,Spec,Main}.lean` and `lean/notes/short/attain/{gen_cert.py,gen_spec.py}`.

Files you own (create): `lean/RKShort/Attain/{ArithPoly,Spec9,Moenius9*,Main9}.lean` (names may differ; tell the
supervisor), `lean/notes/short/attain/gen9.py` (your generator; it may import `gen_cert.py`/`gen_spec.py` read-only;
do not edit those, agent att10 owns them now), blueprint `lean/notes/short/att9_blueprint.md`. Helper prefix `att9_`.
Do not edit the round-1 Lean files (ask the supervisor if a change is needed). Do not import your modules into the
library root `lean/RKShort.lean`: the order-9 kernel check is too heavy for routine library builds; the supervisor
decides how it is built.

Source: `data/moenius13_order9_tower.json` (M. Moenius, doi:10.5281/zenodo.23874041, CC BY 4.0): tower
`ℚ[t, y]/(F(t), y² − P1(t) y − P0(t))`, `F` of degree 8, each coordinate `u(t) + v(t) y` (`tower.uv`; the `fixed`
coordinates are rational; coordinates not listed are 0). spancheck input (supervisor, regenerated from the JSON with the
same md5): `realization/checks/tools/spancheck/inputs/moenius_s13_p9_tower.txt` (converter `convert/moenius_tower.py`);
all conditions through order 9 hold exactly in the tower algebra (82 candidates, 20 retained). Also
`data/moenius13_order9_16_embeddings.json` (16 real embeddings of the primitive element, numerical).

## Targets (the supervisor reviews and freezes them before proofs)

1. `Spec9.lean`: `moeniusF`, `moeniusP0`, `moeniusP1` (polynomials over ℚ or explicit real functions, from the JSON by
   program), the real tableau `moenius9A (θ y : ℝ) : Matrix (Fin 13) (Fin 13) ℝ` and `moenius9b θ y` with entries
   `u(θ) + v(θ) y` written from the JSON by program, with a docstring naming the source. Targets:
   (a) for all real `θ, y` with `F(θ) = 0` and `y² = P1(θ) y + P0(θ)`: `OrderStatement 9 (moenius9A θ y) (moenius9b θ y)`;
   (b) such a real pair exists (say which one: e.g. the root of `F` in an explicit rational interval and the
   corresponding `y`; the intermediate value theorem on `F`, and a positive discriminant `P1² + 4 P0` there by rational
   interval bounds); (c) `Least9Statement : Prop := IsLeast (RealStages 9) 13`, from `classical_nine`
   (`RKShort/Nine.lean`) and `RK.MHasOrder.mCaterpillarOrder`. Reuse `OrderStatement`, `RealStages` from `Spec.lean`.
   Find out numerically how many real points `(θ, y)` the tower has and which corresponds to the method Moenius
   describes (`data/moenius13_order9_16_embeddings.json`, `theta`, `nodes`); report it.
2. Arithmetic `ℚ[t]/(F)` (degree 8; coefficient lists, reduction by the monic `F`) as an `Arith` with an evaluation map
   at any root of `F` (prove `map_mul`: reduction modulo `F` preserves evaluation at a root), then `quad` over it for `y`.
3. Certificate (your generator; exact; mirror-checked in Python) and the kernel check, split into several declarations
   (e.g. a lemma that `prodOK` over a list is the conjunction over parts; no change to `check`), each small enough in
   memory; the estimate was 5–10 min of kernel time and 50–100 GB in one declaration.

## Phases

1. Skeleton: `Spec9.lean`, the arithmetic with its evaluation map statement, the generator, the certificate data file,
   a timing of one part of the kernel check, statements with `sorry` bodies, compiled; the blueprint (with the real
   points found and the memory/time per part). Then **stop and report** (under 300 words) and wait.
2. After the go-ahead: proofs; final report under 250 words with `#print axioms` and peak memory per part.

Rules: `COMMON.md`. Workstation copy `~/rk_short_att9` (built through round 1), cores in your prompt. Small builds
through `~/dh_lean/bin/check.sh`. **Memory (user's instruction):** every kernel run longer than a few minutes or above
about 30 GB runs as a detached job under `systemd-run --user --scope -q -p MemoryMax=96G -p MemorySwapMax=0` (no low
`ulimit -v`), output and a PID file in your copy, peak RSS recorded. Before each launch run `free -g`: if less than about
110 GB is available, split the check into more pieces. Run only one such 96 GB job at a time (the team's one 96 GB slot is yours; agent att10 stays below
30 GB). Never use `native_decide`, `Lean.ofReduceBool`,
`implemented_by`.
