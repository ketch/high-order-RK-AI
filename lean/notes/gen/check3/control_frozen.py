#!/usr/bin/env python3
"""Positive controls for compare_frozen.py (round 3): inject statement changes into the working-tree text of
lean/RKGen/Join.lean in memory and check that analyze() reports them as changed against commit 2317ef43."""
import importlib.util, subprocess
from pathlib import Path
spec = importlib.util.spec_from_file_location("cf", Path(__file__).with_name("compare_frozen.py"))
cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)
REPO = cf.REPO
old = subprocess.run(["git", "-C", str(REPO), "show", "2317ef43:lean/RKGen/Join.lean"], capture_output=True, text=True, check=True).stdout
new = (REPO / "lean/RKGen/Join.lean").read_text()
od, oc = cf.analyze(old)
def changed(text):
    nd, nc = cf.analyze(text)
    out = [k for k, v in od.items() if not v["private"] and (k not in nd or nd[k]["frozen"] != v["frozen"])]
    return out, oc != nc
print("working tree:", changed(new))
inj = [
  ("(hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)\n    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :\n    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) := by",
   "(hN1 : 2 ≤ N1) (hN2 : 1 ≤ N2)\n    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :\n    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) := by"),
  ("RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 2) := by", "RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 1) := by"),
  ("(hT : T.HasOrder p) :", "(hT : T.HasOrder (p + 1)) :"),
  ("T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0 :=", "T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 1 :="),
  ("variable {K : Type*} [Field K]", "variable {K : Type*} [Field K] [CharZero K]"),
]
ok = True
for a, b in inj:
    assert new.count(a) == 1, a
    c, ctx = changed(new.replace(a, b))
    print("injected:", b.split("\n")[0][:60], "->", c, "context changed:", ctx)
    ok &= bool(c) or ctx
print("ALL CONTROLS DETECTED" if ok else "CONTROL MISSED")
