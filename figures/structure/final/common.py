"""Methods, stage counts and bounds for the final figures, and the parts of the two-part construction.

The numbers of stages and the lower bounds are read from the tables in README.md. The number of stages of every file is compared
with the table, so that a figure cannot be drawn with a method that is no longer the best one: if the README has a better method,
change FILES (and PARTS) below and run compute.py again.
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import rkstruct  # noqa: E402  (loading of tableaux and the programs that filled the cache)

ROOT = HERE.parent.parent.parent
R = "realization/"
CLASSICAL = {1: 1, 2: 2, 3: 3, 4: 4, 5: 6, 6: 7, 7: 9, 8: 11}  # minimum numbers of stages, stage_bounds.md

# order: file. The coefficients of the classical methods of orders 4, 5, 6, 8 are in rkstruct.py.
FILES = {"explicit": {
    4: None, 5: None, 6: None, 8: None,
    9: "data/khashin13_order9_refined_S1.txt", 10: "data/stepanov15_order10.txt", 11: "search/solutions/s17_p11_zhang_rkresearch.txt",
    12: R + "one_more/order12_opt/methods/s19_p12_smallcoef.txt", 13: R + "one_more/order13_nonlinear/methods/s22_p13_first.txt",
    14: R + "one_more/order14_nonlinear2/methods/s25_p14_small.txt", 15: R + "checks/order15_28/cert_s28_p15.txt",
    16: R + "one_more/order16_31/methods/s31_p16_first.txt", 17: R + "one_more/order17c/methods/s35_p17_first.txt",
    18: R + "moderate/explicit17to21/methods/s18_40_a.txt", 19: R + "moderate/explicit17to21/methods/s19_44_a.txt",
    20: R + "moderate/explicit20b/methods/s20_47_a.txt", 21: R + "moderate/explicit20to22/methods/s21_52_a.txt",
    22: R + "moderate/explicit20to22/methods/s22_56_a.txt", 23: R + "moderate/explicit9/methods/erk23_60_a.txt",
    24: R + "moderate/explicit7/methods/erk24_65_a.txt", 25: R + "moderate/explicit8/methods/erk25_71_a.txt",
    26: R + "moderate/explicit8/methods/erk26_76_a.txt", 27: R + "moderate/explicit8/methods/erk27_83_a.txt",
    28: R + "moderate/explicit8/methods/erk28_89_a.txt", 29: R + "moderate/explicit6/methods/erk29_96_a.txt",
    30: R + "moderate/explicit6/methods/erk30_102_a.txt", 31: R + "moderate/explicit7/methods/erk31_109_a.txt"},
    "DIRK": {
    14: R + "dirk/order14_nonlinear/methods/s20_p14_first.txt", 15: R + "dirk/order15/methods/s23_p15_first.txt",
    16: R + "dirk/order16b/methods/s26_p16_first.txt", 17: R + "dirk/order17/methods/s29_p17_first.txt",
    18: R + "dirk/order18b/methods/s32_p18_first.txt", 19: R + "dirk/order20/methods/s36_p19_first.txt",
    20: R + "dirk/order20c/methods/s39_p20_first.txt", 21: R + "dirk/order21b/methods/s43_p21_first.txt"}}

# Explicit methods of order 18 and higher (Theorem E of realization/nonlinear/build/NOTES.md), order p = K + e + 3:
# K, e: "fronts" of the two parts (the first part has dense order K + 1), X1: stages of the first part before its marks,
# I: length of the chain at the end of the first part's interval, R0: the other stages of the second part.
# Marks w = K - I (stages of order K + 1 at the end of the first part). s = X1 + w + I + R0 = X1 + K + R0.
# Sources: the tables "Results" in the NOTES.md of the folders in FILES (and explicit3 for K = 9, 10, moderate/explicit for I).
PARTS = {18: dict(K=7, e=8, X1=16, I=5, R0=17), 19: dict(K=8, e=8, X1=19, I=5, R0=17), 20: dict(K=8, e=9, X1=19, I=5, R0=20),
         21: dict(K=9, e=9, X1=23, I=6, R0=20), 22: dict(K=10, e=9, X1=26, I=6, R0=20), 23: dict(K=10, e=10, X1=26, I=6, R0=24),
         24: dict(K=10, e=11, X1=26, I=6, R0=29), 25: dict(K=11, e=11, X1=31, I=7, R0=29), 26: dict(K=11, e=12, X1=31, I=7, R0=34),
         27: dict(K=12, e=12, X1=37, I=7, R0=34), 28: dict(K=13, e=12, X1=42, I=8, R0=34), 29: dict(K=13, e=13, X1=42, I=8, R0=41),
         30: dict(K=13, e=14, X1=42, I=8, R0=47), 31: dict(K=14, e=14, X1=48, I=8, R0=47)}


def _table(head):
    """Rows of the README table whose first line starts with head: {order: number} for the bound and for the methods."""
    lines = (ROOT / "README.md").read_text().splitlines()
    at = [i for i, t in enumerate(lines) if t.startswith(head)]
    assert len(at) == 1, head
    rows = [[c.strip() for c in lines[at[0] + k].strip("|").split("|")][1:] for k in (0, 2, 3)]
    assert len({len(r) for r in rows}) == 1
    num = [[int(re.match(r"\d+", c).group()) for c in r] for r in rows]
    return dict(zip(num[0], num[1])), dict(zip(num[0], num[2]))


LOWER, BEST = {}, {}
for _kind, _head in (("explicit", "| explicit, order |"), ("DIRK", "| DIRK, order |")):
    LOWER[_kind], BEST[_kind] = _table(_head)
LOWER["explicit"].update(CLASSICAL)
BEST["explicit"].update(CLASSICAL)


def stages_in_file(path):
    return max(int(t.split()[1]) for t in open(ROOT / path) if t[:2] in ("a ", "b "))


METHODS = {}  # name: (kind, order, stages, file)
for _kind, _d in FILES.items():
    for _p, _f in _d.items():
        _s = BEST[_kind][_p]
        if _f and _p != 10:  # the file of order 10 has another layout; its length is checked in rkstruct.read_file
            assert stages_in_file(_f) == _s, f"{_kind} order {_p}: README has {_s} stages, {_f} has {stages_in_file(_f)}. Update FILES and PARTS."
        METHODS[("erk" if _kind == "explicit" else "dirk") + str(_p)] = (_kind, _p, _s, _f)
for _p, _q in PARTS.items():
    _q["w"], _q["g"], _q["n"] = _q["K"] - _q["I"], _q["K"] - _q["I"] + 2, _q["K"] + 1
    assert _q["K"] + _q["e"] + 3 == _p and _q["X1"] + _q["K"] + _q["R0"] == BEST["explicit"][_p], _p

for _n, (_kind, _p, _s, _f) in METHODS.items():  # use the methods above in rkstruct
    old = rkstruct.METHODS[_n]
    if old[0] != _f:
        rkstruct.METHODS[_n] = (_f, _s, _p, _kind, 80, "this project")


def structure(name):
    """Cached discrete data of a method: the cache of the drafts if it belongs to the same file, otherwise final/cache."""
    for d in (HERE / "cache", HERE.parent / "cache"):
        f = d / f"{name}.json"
        if f.exists():
            D = json.loads(f.read_text())
            if (D["file"], D["stages"], D["order"]) == (METHODS[name][3], METHODS[name][2], METHODS[name][1]):
                return D
    raise SystemExit(f"no data for {name} with {METHODS[name][2]} stages: run compute.py {name}")


def names(kind=None, low=0, high=999):
    return [n for n, (k, p, _, _) in METHODS.items() if (kind is None or k == kind) and low <= p <= high]
