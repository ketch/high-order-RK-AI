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
# Methods with the fewest stages in README.md as of 2026-12-16. Orders 21 and 22: the 52- and 56-stage methods of this project
# (search/solutions/s52_p21_realization_a.txt, s56_p22_realization_a.txt), whose two parts are recorded; the README cites ChatGPT's
# exact 52- and 56-stage methods, which have as many stages.
S = "search/solutions/"
FILES = {"explicit": {
    4: None, 5: None, 6: None, 8: None,
    9: "data/khashin13_order9_refined_S1.txt", 10: "data/stepanov15_order10.txt", 11: S + "s17_p11_zhang_rkresearch.txt",
    12: S + "s19_p12_realization_smallcoef.txt", 13: S + "s22_p13_realization_first.txt", 14: S + "s25_p14_realization_small.txt",
    15: S + "s28_p15_realization_first.txt", 16: S + "s31_p16_realization_first.txt", 17: S + "s35_p17_realization_first.txt",
    18: S + "s39_p18_realization_first.txt", 19: S + "s43_p19_realization_first.txt", 20: S + "s47_p20_cgpt.txt",
    21: S + "s52_p21_realization_a.txt", 22: S + "s56_p22_realization_a.txt", 23: S + "s60_p23_cgpt.txt",
    24: S + "s65_p24_cgpt.txt", 25: S + "s71_p25_cgpt.txt", 26: S + "s76_p26_cgpt.txt", 27: S + "s83_p27_cgpt.txt",
    28: S + "s88_p28_exactb28w_1.txt", 29: S + "s94_p29_certify29_c29s.txt", 30: S + "s100_p30_certify30.txt",
    31: S + "s107_p31_exactj31P_94.txt", 32: S + "s115_p32_exactZ32s_120.txt", 33: S + "s122_p33_exactA33t_1.txt"},
    "DIRK": {
    14: R + "dirk/order14_nonlinear/methods/s20_p14_first.txt", 15: R + "dirk/order15/methods/s23_p15_first.txt",
    16: R + "dirk/order16b/methods/s26_p16_first.txt", 17: R + "dirk/order17/methods/s29_p17_first.txt",
    18: R + "dirk/order18b/methods/s32_p18_first.txt", 19: R + "dirk/order20/methods/s36_p19_first.txt",
    20: R + "dirk/order20c/methods/s39_p20_first.txt", 21: R + "dirk/order21b/methods/s43_p21_first.txt",
    22: R + "dirk/order22b/methods/s47_p22_first.txt"}}
# Digits used by rkstruct.py for its thresholds (not more than the file has; for the methods drawn before 2026-12-16 the values used then).
DIGITS = {12: 109, 13: 105, 14: 105, 15: 129, 16: 115, 17: 110, 18: 110, 19: 110, 28: 120, 29: 120, 30: 120, 33: 120}  # all others: 80

# Explicit methods of orders 20 to 33 (Theorem E of realization/nonlinear/build/NOTES.md), order p = K + e + 3:
# K, e: "fronts" of the two parts (the first part has dense order K + 1), X1: stages of the first part before its marks,
# I: length of the chain at the end of the first part's interval, R0: the other stages of the second part.
# Marks w = K - I (stages of order K + 1 at the end of the first part). s = X1 + w + I + R0 = X1 + K + R0.
# Sources: the tables "Results" in realization/moderate/explicit6, 7, 8, 9, 12 and 13/NOTES.md (explicit3 for K = 9, 10,
# moderate/explicit for I); orders 28 to 31: explicit12/NOTES.md Sections 1 and 5, explicit13/NOTES.md Section 0,
# explicit32/NOTES.md item 1 (first parts k12_W4a4: X1 = 37, four marks; k13_A1: X1 = 42, five marks; k14_E1: X1 = 48, six marks);
# orders 32, 33: realization/diag32/NOTES.md (k15_s39_1: X1 = 55, six marks, I = 9), realization/explicit33/NOTES.md Section 1
# (k16T1: X1 = 61, seven marks, I = 9); second part TEPt, e = 14, R0 = 45 in both. The exact files of orders 28 and 31 to 33
# (ChatGPT, FINDINGS 219, 224) are within 1e-58 or less of these numerical methods, entry by entry, so the stages are in the same order.
# Orders 18 and 19 are not two-part methods: they are built from both ends (realization/moderate/explicit18two, explicit19two).
# Orders 34 to 41 are not drawn (see NOTES.md, "Files").
PARTS = {20: dict(K=8, e=9, X1=19, I=5, R0=20), 21: dict(K=9, e=9, X1=23, I=6, R0=20), 22: dict(K=10, e=9, X1=26, I=6, R0=20),
         23: dict(K=10, e=10, X1=26, I=6, R0=24), 24: dict(K=10, e=11, X1=26, I=6, R0=29), 25: dict(K=11, e=11, X1=31, I=7, R0=29),
         26: dict(K=11, e=12, X1=31, I=7, R0=34), 27: dict(K=12, e=12, X1=37, I=7, R0=34), 28: dict(K=12, e=13, X1=37, I=8, R0=39),
         29: dict(K=13, e=13, X1=42, I=8, R0=39), 30: dict(K=13, e=14, X1=42, I=8, R0=45), 31: dict(K=14, e=14, X1=48, I=8, R0=45),
         32: dict(K=15, e=14, X1=55, I=9, R0=45), 33: dict(K=16, e=14, X1=61, I=9, R0=45)}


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
    old = rkstruct.METHODS.get(_n, (None, 0, 0, _kind, 100, "this project"))
    if old[0] != _f:
        rkstruct.METHODS[_n] = (_f, _s, _p, _kind, DIGITS.get(_p, 80) if _kind == "explicit" else old[4], old[5])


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
