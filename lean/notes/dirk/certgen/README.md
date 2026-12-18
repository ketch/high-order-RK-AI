# Certificate generators for `lem:step` (Lean files `RKShort/Dirk/Alg.lean`, `Step.lean`)

Scripts used to produce the `linear_combination` coefficients; the Lean files check them with `ring`.

* `M = 1` (`dk_step1_alg`): `python3 dk_gen.py` writes `dk_certs.json`; `python3 dk_emit.py PATH/TO/Alg.lean` appends
  the lemma. The cofactors `L1`, `L2` in `dk_gen.py` come from Singular
  `lift` (ideal of the coefficients of eq. `eq:N` in `T`).
* `M = 2, 3` (`dk_step2_alg`, `dk_step3_alg`): `python3 dk_lift.py M` writes `s5_M.sing`; run it with Singular
  (`Singular -q s5_M.sing > out5_M.txt`); then `python3 dk_emitM3.py M` (needs `out5_M.txt` in the current
  folder) writes `stepM.lean`, which was pasted into `Step.lean`. The script asserts every identity in sympy
  before writing.
