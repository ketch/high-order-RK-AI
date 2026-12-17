"""Write docs/_data/bounds.json, the data of the site's bounds chart and tables, and copy the figures into docs/assets.

Run from any directory:  python3 docs/tools/build_data.py          (writes the files)
                         python3 docs/tools/build_data.py --check  (writes nothing; exit 1 if a file would change)

Sources (nothing is typed twice):
- README.md, tables "| explicit, order |" and "| DIRK, order |": lower bounds and best methods, parsed by
  figures/stage_bounds.py (imported with saving of figures switched off);
- figures/lower_bounds.txt: lower bounds for orders 12 to 100;
- figures/stage_bounds.py construction(p): stage count of the general construction (FINDINGS 55, 268);
- figures/order_conditions.py: number of order conditions.
The short descriptions of sources and the file paths below (SOURCES_*) are the only hand-written data. The script stops
if a number in them disagrees with the tables, or if a path is not tracked by git.
"""
import csv
import io
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402

DOCS = Path(__file__).resolve().parent.parent
ROOT = DOCS.parent
sys.path.insert(0, str(ROOT / "figures"))
matplotlib.figure.Figure.savefig = lambda *a, **k: None  # importing stage_bounds must not write figures/stage_bounds.svg
import stage_bounds as sb  # noqa: E402
from order_conditions import count  # noqa: E402

AS_OF = "2026-12-17"
LAST_FINDINGS = 269

# ---------------------------------------------------------------------------------------------------------------
# Hand-written: who found each bound, which FINDINGS items record it, and where the files are.
# Explicit methods, upper bounds: order -> (stages, text, FINDINGS items, files).
SOL = "search/solutions/"
SOURCES_UP = {
    5: (6, "Classical methods.", [], []),
    6: (7, "Classical methods.", [], []),
    7: (9, "Classical methods.", [], []),
    8: (11, "A. R. Curtis (1970).", [], []),
    9: (13, "S. Khashin (2009, numerical); M. Moenius (2026, exact algebraic coefficients).", [],
        ["data/moenius13_order9_tower.json", "verify_moenius13.py"]),
    10: (15, "M. Stepanov (ETNA 63, 2025), exact coefficients.", [],
         ["data/stepanov15_order10.txt", "verify_stepanov15.py"]),
    11: (17, "D. K. Zhang (RKResearch, 2026), with a Lean proof.", [31],
         [SOL + "s17_p11_zhang_rkresearch.txt"]),
    12: (19, "Real algebraic coefficients; existence proved with ball arithmetic (high-order-RK-AI, 2026).", [67, 72],
         [SOL + "s19_p12_realization_smallcoef.txt", SOL + "s19_p12_realization_balanced.txt",
          SOL + "s19_p12_realization_minerr.txt"]),
    13: (22, "Real algebraic coefficients; existence proved with ball arithmetic (high-order-RK-AI, 2026).", [71],
         [SOL + "s22_p13_realization_first.txt"]),
    14: (25, "Real algebraic coefficients; existence proved with ball arithmetic (high-order-RK-AI, 2026).", [74, 80],
         [SOL + "s25_p14_realization_first.txt", SOL + "s25_p14_realization_small.txt"]),
    15: (28, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).",
         [78, 82], [SOL + "s28_p15_realization_first.txt"]),
    16: (31, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [95, 137],
         [SOL + "s31_p16_realization_first.txt", "realization/checks/orders16_21_exact/"]),
    17: (35, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [132, 145],
         [SOL + "s35_p17_realization_first.txt", "realization/checks/order17_exact/"]),
    18: (39, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [142, 148],
         [SOL + "s39_p18_realization_first.txt", "realization/checks/orders18_19_exact/"]),
    19: (43, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [144, 149],
         [SOL + "s43_p19_realization_first.txt", "realization/checks/orders18_19_exact/"]),
    20: (47, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [127, 146],
         [SOL + "s47_p20_cgpt.txt", "realization/checks/orders20_23_exact/"]),
    21: (52, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [115, 138],
         [SOL + "s52_p21_cgpt.txt", "realization/checks/orders16_21_exact/"]),
    22: (56, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [116, 141],
         [SOL + "s56_p22_cgpt.txt", "realization/checks/order22_exact/"]),
    23: (60, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [136, 147],
         [SOL + "s60_p23_cgpt.txt", "realization/checks/orders20_23_exact/"]),
    24: (65, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [131, 154],
         [SOL + "s65_p24_cgpt.txt", "realization/checks/orders24_25_exact/"]),
    25: (71, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [133, 155],
         [SOL + "s71_p25_cgpt.txt", "realization/checks/orders24_25_exact/"]),
    26: (76, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [134, 158],
         [SOL + "s76_p26_cgpt.txt", "realization/checks/orders26_27_exact/"]),
    27: (83, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [134, 159],
         [SOL + "s83_p27_cgpt.txt", "realization/checks/orders26_27_exact/"]),
    28: (88, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [156, 224],
         [SOL + "s88_p28_exactb28w_1.txt"]),
    29: (94, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [140, 191],
         [SOL + "s94_p29_certify29_c29.txt", "realization/certify29/"]),
    30: (100, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [152, 190],
         [SOL + "s100_p30_certify30.txt", "realization/certify30/"]),
    31: (107, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [162, 224],
         [SOL + "s107_p31_exactj31P_94.txt"]),
    32: (115, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [193, 224],
         [SOL + "s115_p32_exactZ32s_120.txt"]),
    33: (122, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [203, 219],
         [SOL + "s122_p33_exactA33t_1.txt", "cgpt/exact33-34/"]),
    34: (131, "Existence of a method with real algebraic coefficients near the stored one, proved with interval arithmetic (high-order-RK-AI, 2026).", [219],
         [SOL + "s131_p34_exactB34a_1.txt", "cgpt/exact33-34/"]),
    35: (140, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [221],
         [SOL + "s140_p35_reduced_1.txt", "cgpt/reduced33-38/"]),
    36: (147, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [227],
         [SOL + "s147_p36_reduced_1.txt", "cgpt/order36-gap/"]),
    37: (157, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [221],
         [SOL + "s157_p37_reduced_1.txt", "cgpt/reduced33-38/"]),
    38: (166, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [221],
         [SOL + "s166_p38_reduced_1.txt", "cgpt/reduced33-38/"]),
    39: (172, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [225],
         [SOL + "s172_p39_exact_1.txt", "cgpt/order39-40/"]),
    40: (180, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [225],
         [SOL + "s180_p40_exact_1.txt", "cgpt/order39-40/"]),
    41: (187, "Real algebraic coefficients; existence proved with interval arithmetic (high-order-RK-AI, 2026).", [228],
         [SOL + "s187_p41_exact_1.txt", "cgpt/order41/"]),
    50: (266, "Rational coefficients (high-order-RK-AI, 2026).", [263],
         [SOL + "s266_p50_rational_1.txt", "cgpt/order50/"]),
    60: (348, "Rational coefficients (high-order-RK-AI, 2026).", [264],
         [SOL + "s348_p60_rational_1.txt", "cgpt/order60/"]),
    100: (769, "Rational coefficients, stored as an exact recipe (high-order-RK-AI, 2026).", [267],
          [SOL + "s769_p100_README.md", "cgpt/order100/"]),
}
CONSTRUCTION = ("General construction: rational methods with this many stages exist (a count from a proof; no method is "
                "stored) (high-order-RK-AI, 2026, with ideas of M. Moenius).", [55, 268], ["realization/nonlinear/PROOF.md"])

# Explicit methods, lower bounds: order -> (text, FINDINGS items). Orders not listed get LOWER_GENERAL.
SOURCES_LOW = {
    5: ("J. C. Butcher (1964, 1965).", []), 6: ("J. C. Butcher (1964, 1965).", []), 7: ("J. C. Butcher (1965).", []),
    8: ("J. C. Butcher (1985).", []),
    9: ("From the conditions for linear problems; also proved in Lean (high-order-RK-AI, 2026).", [40]),
    10: ("From the conditions for linear problems (high-order-RK-AI, 2026).", [37, 43]),
    11: ("From the conditions for linear problems (high-order-RK-AI, 2026).", [42]),
    12: ("From the conditions for linear problems (high-order-RK-AI, 2026).", [46, 63]),
    13: ("From the conditions for linear problems (high-order-RK-AI, 2026).", [48, 60]),
    14: ("No 24-stage method, even for linear problems; computer-assisted proof (high-order-RK-AI, 2026).",
         [265, 266]),
    16: ("A separate proof excludes 29 stages (high-order-RK-AI, 2026).", [151]),
    17: ("A separate proof excludes 32 stages (high-order-RK-AI, 2026).", [166]),
    18: ("A separate proof excludes 35 stages (high-order-RK-AI, 2026).", [164]),
}
LOWER_GENERAL = ("Counting arguments for the conditions of linear problems y' = M(t)y (high-order-RK-AI, 2026).",
                 [49, 50, 51, 153, 160, 161, 163, 173, 205])

# DIRK methods: order -> (stages, numerical?, text, FINDINGS items, files).
DIRK_UP = {
    12: (15, False, "D. K. Zhang (RKResearch).", [], []),
    13: (18, False, "D. K. Zhang (RKResearch).", [], []),
    14: (20, False, "Real algebraic coefficients; existence proved (high-order-RK-AI, 2026).", [70],
         ["realization/dirk/order14_nonlinear/methods/"]),
    15: (23, False, "Real algebraic coefficients; existence proved (high-order-RK-AI, 2026).", [75],
         ["realization/dirk/order15/methods/"]),
    16: (26, False, "Existence proved (high-order-RK-AI, 2026).", [79, 81], ["realization/dirk/order16b/methods/"]),
    17: (29, False, "Real algebraic coefficients; existence proved (high-order-RK-AI, 2026).", [88, 93],
         ["realization/dirk/order17/methods/"]),
    18: (32, True, "Numerical only (high-order-RK-AI, 2026).", [94], ["realization/dirk/order18b/methods/"]),
    19: (36, True, "Numerical only (high-order-RK-AI, 2026).", [104], ["realization/dirk/order20/methods/"]),
    20: (39, True, "Numerical only (high-order-RK-AI, 2026).", [125], ["realization/dirk/order20c/methods/"]),
    21: (43, True, "Numerical only (high-order-RK-AI, 2026).", [135], ["realization/dirk/order21b/methods/"]),
    22: (47, True, "Numerical only (high-order-RK-AI, 2026).", [139], ["realization/dirk/order22b/methods/"]),
}
DIRK_LOW = ("From the conditions for linear problems y' = M(t)y (high-order-RK-AI, 2026).", [58])

# DOI links in the source texts above: the part of the text to link -> DOI. Each DOI was checked (2026-12-17)
# against the paper's metadata (Crossref; J-STAGE for Ono; doi.org for Zenodo). The text of each part must occur
# exactly once in every source text that contains it.
DOI = {
    "Butcher1964": "10.1017/S1446788700023387",   # J. Austral. Math. Soc. 4 (1964) 179-194
    "Butcher1965": "10.1090/S0025-5718-1965-0179943-X",  # Math. Comp. 19 (1965) 408-417
    "Butcher1985": "10.1007/BF01935372",  # BIT 25 (1985) 521-540
    "Curtis1970": "10.1007/BF02219778",  # Numer. Math. 16 (1970) 268-277
    "Stepanov2025": "10.1553/etna_vol63s609",  # ETNA 63 (2025) 609-626
    "Moenius13": "10.5281/zenodo.23874041",  # exact 13-stage method of order 9
    "Moenius32": "10.5281/zenodo.24887326",  # Theta(p^{3/2}) stages
}
TEXT_LINKS = {
    "J. C. Butcher (1964, 1965).": [("1964", "Butcher1964"), ("1965", "Butcher1965")],
    "J. C. Butcher (1965).": [("J. C. Butcher (1965)", "Butcher1965")],
    "J. C. Butcher (1985).": [("J. C. Butcher (1985)", "Butcher1985")],
    "A. R. Curtis (1970).": [("A. R. Curtis (1970)", "Curtis1970")],
    SOURCES_UP[9][1]: [("M. Moenius (2026, exact algebraic coefficients)", "Moenius13")],
    SOURCES_UP[10][1]: [("M. Stepanov (ETNA 63, 2025)", "Stepanov2025")],
    CONSTRUCTION[0]: [("M. Moenius", "Moenius32")],
}

# Lean theorems linked from the page Lower bounds (key -> (file, theorem)). The link goes to the theorem's doc
# comment; build() finds the line, so the links stay right when the files change.
LEAN = {
    "o567": ("lean/RKShort/Count.lean", "classical_stages_567"),
    "o8": ("lean/RKShort/Eight.lean", "classical_eight"),
    "o9": ("lean/RKShort/Nine.lean", "classical_nine"),
    "o10": ("lean/RKShort/Ten.lean", "classical_ten"),
    "general": ("lean/RKShort/General.lean", "classical_general"),
    "higher_even": ("lean/RKShort/Higher.lean", "classical_higher_even"),
    "higher_odd": ("lean/RKShort/Higher.lean", "classical_higher_odd"),
}


def lean_links():
    """key -> "file#L<line>" of the doc comment of each theorem in LEAN."""
    out = {}
    for key, (path, name) in LEAN.items():
        if not tracked(path):
            fail(f"{path} is not tracked by git")
        rows = (ROOT / path).read_text().splitlines()
        hits = [i for i, t in enumerate(rows) if re.match(rf"theorem {re.escape(name)}\b", t)]
        if len(hits) != 1:
            fail(f"theorem {name} found {len(hits)} times in {path}")
        i = hits[0]
        while i > 0 and not rows[i].startswith("/--"):
            i -= 1
            if rows[i].strip() == "" or rows[i].startswith("theorem") or rows[i].startswith("lemma"):
                fail(f"theorem {name} in {path} has no doc comment just above it")
        out[key] = f"{path}#L{i + 1}"
    return out


def links(text):
    """[[part, url], ...] for the parts of a source text that link to a DOI (the text may carry a prefix)."""
    out = []
    for base, parts in TEXT_LINKS.items():
        if text.endswith(base):
            for part, key in parts:
                if text.count(part) != 1:
                    fail(f"link text {part!r} occurs {text.count(part)} times in {text!r}")
                out.append([part, "https://doi.org/" + DOI[key]])
    return out

# ---------------------------------------------------------------------------------------------------------------


def conditions(p):
    """Number of order conditions as text: exact below 10^9, else m.mm × 10^k (exact integers above 2^53 would be
    rounded by JavaScript)."""
    n = count(p)
    if n < 10**9:
        return f"{n:,}"
    m, k = f"{n:.2e}".split("e")
    return f"{m} × 10" + str(int(k)).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))


def fail(msg):
    raise SystemExit("build_data.py: " + msg)


def tracked(path):
    """True if git tracks the file, or some file below the folder."""
    out = subprocess.run(["git", "-C", str(ROOT), "ls-files", "--", path], capture_output=True, text=True, check=True)
    return bool(out.stdout.strip())


def lower_bounds():
    low = {p: sb.lower[p] for p in sb.lower if p < 12}
    for row in (ROOT / "figures" / "lower_bounds.txt").read_text().splitlines():
        if row.strip() and not row.startswith("#"):
            p, s = map(int, row.split())
            low[p] = s
    if sorted(low) != list(range(1, 101)):
        fail("lower bounds do not cover orders 1 to 100")
    for p in sb.lower:
        if low[p] != sb.lower[p]:
            fail(f"order {p}: README lower bound {sb.lower[p]}, lower_bounds.txt {low[p]}")
    return low


def dirk_table():
    cells = sb.read_rows("| DIRK, order |", (0, 2, 3))
    orders = [int(c) for c in cells[0]]
    low = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, cells[1])}
    up = {p: int(re.match(r"\d+", c).group()) for p, c in zip(orders, cells[2])}
    num = {p for p, c in zip(orders, cells[2]) if c.endswith("*")}
    return orders, low, up, num


def build():
    low = lower_bounds()
    if sb.numerical:
        fail(f"README marks explicit orders {sorted(sb.numerical)} as numerical; this script assumes none")
    # Best method of each order: stored or proved methods, otherwise the construction; a method of order q also has
    # every lower order.
    own = {}
    for p in range(1, 101):
        if p in SOURCES_UP or p in sb.CLASSICAL:
            own[p] = sb.best[p] if p in sb.best else SOURCES_UP[p][0]
        elif p >= 3:
            own[p] = sb.construction(p)
        else:
            own[p] = p
    for p, (s, *_r) in SOURCES_UP.items():
        if p in sb.best and sb.best[p] != s:
            fail(f"order {p}: README has {sb.best[p]} stages, SOURCES_UP {s}")
    for p in sb.best:
        if p >= 5 and p not in SOURCES_UP:
            fail(f"order {p} is in the README table but not in SOURCES_UP")
    rows = []
    for p in range(1, 101):
        q = min((q for q in own if q >= p), key=lambda q: (own[q], q))
        up = own[q]
        if p <= 4:
            kind, text, items, files = "classical", "Classical methods.", [], []
        elif q in SOURCES_UP:
            kind = "classical" if p <= 8 else "method"
            _s, text, items, files = SOURCES_UP[q]
        else:
            kind = "construction"
            text, items, files = CONSTRUCTION
        if q != p:
            text = f"The method of order {q} (a method of order {q} also has order {p}). " + text
        ltext, litems = SOURCES_LOW.get(p, LOWER_GENERAL if p >= 15 else ("Elementary: s ≥ p.", []))
        if p <= 4:
            ltext, litems = "Elementary: s ≥ p.", []
        for f in files:
            if not tracked(f):
                fail(f"order {p}: {f} is not tracked by git")
        rows.append(dict(p=p, conditions=conditions(p), lower=low[p], upper=up, via=q if q != p else None, kind=kind,
                         upper_text=text, upper_links=links(text), upper_findings=items, files=files,
                         lower_text=ltext, lower_links=links(ltext), lower_findings=litems))
    for r in rows:
        if not r["lower"] <= r["upper"]:
            fail(f"order {r['p']}: lower {r['lower']} > upper {r['upper']}")
        if r["upper"] > sb.construction(r["p"]) and r["p"] >= 3:
            fail(f"order {r['p']}: upper bound above the construction")

    orders, dlow, dup, dnum = dirk_table()
    if sorted(DIRK_UP) != orders:
        fail("DIRK orders differ from README")
    dirk = []
    for p in orders:
        s, numerical, text, items, files = DIRK_UP[p]
        if s != dup[p] or numerical != (p in dnum):
            fail(f"DIRK order {p}: README {dup[p]}{'*' if p in dnum else ''}, DIRK_UP {s}{'*' if numerical else ''}")
        for f in files:
            if not tracked(f):
                fail(f"DIRK order {p}: {f} is not tracked by git")
        dirk.append(dict(p=p, conditions=conditions(p), lower=dlow[p], upper=s, kind="numerical" if numerical else "method",
                         upper_text=text, upper_links=links(text), upper_findings=items, files=files,
                         lower_text=DIRK_LOW[0], lower_links=links(DIRK_LOW[0]), lower_findings=DIRK_LOW[1]))
    used = {b for b in TEXT_LINKS for r in rows + dirk if r["upper_text"].endswith(b) or r["lower_text"].endswith(b)}
    if used != set(TEXT_LINKS):
        fail(f"TEXT_LINKS entries not used: {sorted(set(TEXT_LINKS) - used)}")
    formulas = dict(
        upper=[[p, round(2 / 3 * p**1.5 + 3 * p, 3)] for p in range(3, 101)],
        lower=[[p, round(2 / 3 * (p // 2 - 3)**1.5 - (p // 2) / 2, 3)] for p in range(6, 101)
               if 2 / 3 * (p // 2 - 3)**1.5 - (p // 2) / 2 >= 0],
    )
    # Line of each cited FINDINGS item, for links of the form FINDINGS.md?plain=1#L<line>.
    at = {}
    for i, t in enumerate((ROOT / "FINDINGS.md").read_text().splitlines(), 1):
        m = re.match(r"(\d+)\. \*\*", t)
        if m:
            at.setdefault(int(m.group(1)), i)
    if max(at) != LAST_FINDINGS:
        fail(f"FINDINGS.md ends with item {max(at)}, LAST_FINDINGS is {LAST_FINDINGS}: update AS_OF and LAST_FINDINGS")
    cited = sorted({n for r in rows + dirk for n in r["upper_findings"] + r["lower_findings"]} | set(EXTRA_FINDINGS))
    missing = [n for n in cited if n not in at]
    if missing:
        fail(f"FINDINGS items {missing} not found")
    return dict(as_of=AS_OF, last_findings=LAST_FINDINGS, explicit=rows, dirk=dirk, formulas=formulas,
                findings_lines={str(n): at[n] for n in cited}, lean=lean_links())


def cited_on_pages():
    """Item numbers written as "FINDINGS n, m–k" on the pages of the site (assets/js/findings-links.js links them)."""
    found = set()
    for f in list(DOCS.glob("*.md")) + list(DOCS.glob("_layouts/*.html")):
        text = f.read_text()
        cells = [m.group(1) for m in re.finditer(r"FINDINGS((?:,?\s+(?:items?\s+)?\d+(?:[–-]\d+)?)+)", text)]
        # Markdown tables with a column headed "Details" (the last column): its cells hold bare numbers.
        rows = text.splitlines()
        for i, row in enumerate(rows):
            if row.startswith("|") and row.rstrip().endswith("| Details |"):
                j = i + 2
                while j < len(rows) and rows[j].startswith("|"):
                    cells.append(rows[j].rstrip().rstrip("|").split("|")[-1])
                    j += 1
        for cell in cells:
            for a, b in re.findall(r"(\d+)(?:[–-](\d+))?", cell):
                found.add(int(a))
                if b:
                    found.add(int(b))
    return found


EXTRA_FINDINGS = cited_on_pages()


# Figures copied into the site: source (relative to ROOT) -> destination (relative to docs/assets).
COPIES = {
    "figures/stage_bounds.svg": "figures/stage_bounds.svg",
    "figures/stage_differences.svg": "figures/stage_differences.svg",
    "figures/stage_bounds_large.svg": "figures/stage_bounds_large.svg",
}
for name in ("f04_orders", "f06_excess", "f08_equal_nodes", "f09_narrow", "f10_trees"):
    COPIES[f"figures/structure/final/{name}.svg"] = f"structure/{name}.svg"
COPIES["figures/history/stage_bounds_history.mp4"] = "history/stage_bounds_history.mp4"
COPIES["figures/history/stills/still_final.png"] = "history/still_final.png"


def csv_text(d):
    """The table of bounds as CSV (assets/data/bounds.csv, linked from the page Bounds). The number of order
    conditions is the exact integer; sources are the short texts of the page."""
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["class", "order", "order_conditions", "lower_bound", "best_method", "best_method_kind",
                "best_method_source", "lower_bound_source", "findings_best_method", "findings_lower_bound",
                "as_of"])
    for cls, rows in (("explicit", d["explicit"]), ("dirk", d["dirk"])):
        for r in rows:
            w.writerow([cls, r["p"], count(r["p"]), r["lower"], r["upper"], r["kind"], r["upper_text"],
                        r["lower_text"], " ".join(map(str, r["upper_findings"])),
                        " ".join(map(str, r["lower_findings"])), d["as_of"]])
    return out.getvalue()


def main():
    check = "--check" in sys.argv[1:]
    built = build()
    data = json.dumps(built, indent=1, ensure_ascii=False) + "\n"
    changed = []
    for target, text in ((DOCS / "_data" / "bounds.json", data), (DOCS / "assets" / "data" / "bounds.csv", csv_text(built))):
        if not target.exists() or target.read_text() != text:
            changed.append(str(target.relative_to(ROOT)))
            if not check:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text(text)
    for src, dst in COPIES.items():
        s, d = ROOT / src, DOCS / "assets" / dst
        if not s.exists():
            fail(f"{src} is missing")
        if not d.exists() or d.read_bytes() != s.read_bytes():
            changed.append(str(d.relative_to(ROOT)))
            if not check:
                d.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(s, d)
    print(("would change: " if check else "changed: ") + (", ".join(changed) if changed else "nothing"))
    if check and changed:
        sys.exit(1)


if __name__ == "__main__":
    main()
