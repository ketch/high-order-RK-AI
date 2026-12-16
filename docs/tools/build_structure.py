"""Write docs/structure.md from figures/structure/README.md.

Run from any directory:  python3 docs/tools/build_structure.py          (writes the page)
                         python3 docs/tools/build_structure.py --check  (writes nothing; exit 1 if it would change)

The page is the README with (1) inline math $...$ written as kramdown's $$...$$, (2) links made absolute (figures to
the site's copies in assets/structure/, files to GitHub), (3) no links to the manuscripts in writeup/, and (4) the
wording changed from "our project" to a neutral description of the results (REPLACE below). The script stops if an
expected phrase is missing (the README changed: update REPLACE) or if the result still contains a writeup link, a
relative link or first-person wording. The figure copies are made by build_data.py.
"""
import re
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parent.parent
ROOT = DOCS.parent
SRC = ROOT / "figures" / "structure" / "README.md"
DST = DOCS / "structure.md"

FRONT = """---
layout: default
title: The structure of the methods
description: Patterns in the explicit and DIRK Runge–Kutta methods with the fewest stages known, in five figures.
---

"""
NOTES = "[`figures/structure/final/NOTES.md`]({{ site.blob }}figures/structure/final/NOTES.md)"
LOWER = "the page [Lower bounds]({{ '/lower-bounds/' | relative_url }})"

# (old, new): each old text must occur exactly once in the README after the math conversion.
REPLACE = [
    ("These figures show patterns in the methods with the fewest stages known to us. They use the methods in the main "
     "[README](../../README.md) as of",
     "These figures show patterns in the methods with the fewest stages known. They use the methods in the table on the "
     "page [Bounds]({{ '/bounds/' | relative_url }}) as of"),
    ("The explicit methods of orders 34 to 41 are not drawn: the check of order 34 needs more computing time than was "
     "available for this update, and the methods of orders 35 to 41 are built in a different way (see "
     "[`final/NOTES.md`](final/NOTES.md)).",
     "The explicit methods of orders 34 to 41 are not drawn yet; those of orders 35 to 41 are built in a different way."),
    ("Nothing here is peer reviewed. Each section", "The results on this page are not peer reviewed. Each section"),
    ("see [`short_proofs.tex`](../../writeup/proof/short_proofs.tex).", f"see {LOWER}."),
    ("**Two-part methods.** Our explicit methods of orders 20 to 33 consist of two parts.",
     "**Two-part methods.** The explicit methods of orders 20 to 33 shown here consist of two parts."),
    ("[these notes](../../realization/nonlinear/build/NOTES.md)",
     "[these notes]({{ site.blob }}realization/nonlinear/build/NOTES.md)"),
    ("The methods of orders 18 and 19 are built differently, from both ends, as our DIRK methods:",
     "The methods of orders 18 and 19 are built differently, from both ends, like the DIRK methods shown here:"),
    ("and the theorems for these orders in [`short_proofs.tex`](../../writeup/proof/short_proofs.tex) show that this "
     "stage is needed.",
     f"and the theorems for these orders (see {LOWER}) show that this stage is needed."),
    ("are proved in this project (not peer reviewed; at order 14 with a computer-assisted case analysis).",
     "are proved (high-order-RK-AI, 2026; not peer reviewed; at order 14 with a computer-assisted case analysis)."),
    ("The lemma \"Opening\" in [`short_proofs.tex`](../../writeup/proof/short_proofs.tex) shows",
     "A lemma (\"Opening\", high-order-RK-AI, 2026) shows"),
    ("but we did not test this condition for all methods shown.",
     "but this condition has not been tested for all methods shown."),
    ("also have narrow places, which we have not explained.", "also have narrow places, which are not explained."),
    ("and for all 116 files of methods of full order that we could test in a survey of the repository on 2026-12-08.",
     "and for all 116 files of methods of full order that could be tested in a survey of the repository on "
     "2026-12-08."),
    ("We have no proof and no counterexample.", "There is no proof and no counterexample."),
]
# The README's last section ("How the data were checked") is replaced by this one.
DATA = f"""## Data

The dimensions, orders, nodes and ranks were computed in high precision and compared with a second, independent
program, with no disagreement. For the largest methods the stored digits do not decide some dimensions at large
$$k$$; everything drawn in Sections 1 and 2 was compared. The programs, the sources of the methods and open questions
are in {NOTES}.
"""


def build():
    t = SRC.read_text().split("\n", 1)[1].lstrip("\n")  # without the title line
    # Inline math $...$ -> $$...$$, keeping display math $$...$$ as it is.
    display = []
    t = re.sub(r"\$\$.*?\$\$", lambda m: display.append(m.group(0)) or f"@@D{len(display) - 1}@@", t, flags=re.S)
    t = re.sub(r"(?<!\$)\$([^$\n]+?)\$(?!\$)", r"$$\1$$", t)
    for i, d in enumerate(display):
        t = t.replace(f"@@D{i}@@", d)
    for old, new in REPLACE:
        n = t.count(old)
        if n != 1:
            raise SystemExit(f"build_structure.py: expected once, found {n} times in {SRC.name}: {old[:80]!r}")
        t = t.replace(old, new)
    at = t.index("## How the data were checked")
    t = t[:at] + DATA
    t = re.sub(r"!\[([^\]]*)\]\(final/(f\d\d_\w+)\.svg\)",
               lambda m: f"![{m.group(1)}]({{{{ '/assets/structure/{m.group(2)}.svg' | relative_url }}}})", t)
    bad = [line for line in t.splitlines()
           if re.search(r"writeup|\]\((?!https?:|\{\{)|\bour\b|\bwe (did|have|could)\b|this project", line, re.I)]
    if bad:
        raise SystemExit("build_structure.py: left in the page:\n" + "\n".join(bad))
    return FRONT + t


def main():
    page = build()
    if DST.exists() and DST.read_text() == page:
        print("structure.md: unchanged")
        return
    if "--check" in sys.argv[1:]:
        print("structure.md: would change")
        sys.exit(1)
    DST.write_text(page)
    print("structure.md: written")


if __name__ == "__main__":
    main()
