"""Write lean/RKGen/NgenTable.lean: construction(p) of figures/stage_bounds.py for p = 3..PMAX.

Run from any directory: python3 lean/notes/gen/gen_ngen_table.py
The values come from figures/stage_bounds.py itself (imported, not copied). Importing that module runs its
plotting code; savefig is replaced by a no-op first, so that the import does not rewrite
figures/stage_bounds.svg. The Lean file checks, by kernel evaluation, that RKGen.Ngen p equals these values.
"""
import contextlib
import io
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402

PMAX = 200
root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(root / "figures"))
matplotlib.figure.Figure.savefig = lambda *args, **kwargs: None
with contextlib.redirect_stdout(io.StringIO()):
    import stage_bounds  # noqa: E402

values = [stage_bounds.construction(p) for p in range(3, PMAX + 1)]
assert values[:10] == [3, 5, 7, 11, 16, 19, 22, 28, 35, 39]  # PROOF.md step 7 and GENERAL_PLAN.md Section 1

rows = [", ".join(str(v) for v in values[k:k + 20]) for k in range(0, len(values), 20)]
body = ",\n  ".join(rows)
lean = f"""import RKGen.Spec

/-!
# `Ngen p` agrees with `construction(p)` of `figures/stage_bounds.py` for `3 ≤ p ≤ {PMAX}`

Written by `lean/notes/gen/gen_ngen_table.py`, which imports `figures/stage_bounds.py` and calls its
`construction(p)`. Do not edit by hand.
-/

namespace RKGen

/-- `construction(p)` of `figures/stage_bounds.py` for `p = 3, ..., {PMAX}` (in this order). -/
def ngenTable : List ℕ := [
  {body}]

/-- Kernel evaluation of `Ngen` against the table. -/
theorem ngen_table : (List.range' 3 {PMAX - 2}).map Ngen = ngenTable := by decide +kernel

/-- `Ngen p` is entry `p - 3` of `ngenTable`, for `3 ≤ p ≤ {PMAX}`. -/
theorem Ngen_eq_table (p : ℕ) (h3 : 3 ≤ p) (h : p ≤ {PMAX}) : ngenTable[p - 3]? = some (Ngen p) := by
  rw [← ngen_table, List.getElem?_map, List.getElem?_range' (by omega)]
  simp only [Option.map_some]
  congr 2
  omega

end RKGen
"""
out = root / "lean" / "RKGen" / "NgenTable.lean"
out.write_text(lean)
print(f"wrote {out.relative_to(root)}: {len(values)} values, p = 3..{PMAX}")
