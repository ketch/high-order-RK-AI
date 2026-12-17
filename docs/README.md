# The project's website (GitHub Pages)

This folder is the source of https://ketch.github.io/high-order-RK-AI/, published by GitHub Pages from the `main`
branch, folder `/docs`, with GitHub's own Jekyll build (no workflow). This file is excluded from the site.

## Files

| file | content |
|---|---|
| `_config.yml` | site settings (restart Jekyll after editing) |
| `_data/nav.yml` | navigation links, reloaded by `jekyll serve` when edited |
| `_layouts/default.html` | the one page layout (header, footer, MathJax, the sidebar of section links) |
| `_includes/linked.html` | a source text with its DOI links (used on the page Bounds) |
| `*.md` | the pages; math as `$$...$$` (kramdown) or `\(...\)` inside raw HTML |
| `_data/bounds.json` | bounds, sources, file paths and FINDINGS line numbers; **generated**, do not edit |
| `assets/data/bounds.csv` | the same bounds as CSV (linked from the chart); **generated** |
| `assets/js/bounds-chart.js` | the interactive chart on the page Bounds (no libraries); `?p=14` (and `&class=dirk`) in the address selects and keeps an order |
| `assets/js/toc.js` | marks the section being read in the sidebar |
| `assets/js/findings-links.js` | turns FINDINGS references in prose, tables and the chart into named, numbered links to `FINDINGS.md`. Add new descriptions in `labels` or in the number groups below it. |
| `assets/figures/`, `assets/structure/`, `assets/history/` | copies from `figures/` and site-specific SVGs drawn by the scripts below |
| `tools/build_data.py` | writes `_data/bounds.json`, `assets/data/bounds.csv` and the copies |
| `tools/draw_caterpillars.py` | draws `assets/figures/caterpillars.svg` (page Lower bounds) |
| `tools/draw_progress.py` | draws `assets/figures/progress.svg` (AI & discovery) from the project log and proof commits for the 72 hours on either side of December 7 at 06:48 |
| `tools/draw_stepanov.py` | verifies the five zero columns and grouped Lobatto weights in exact arithmetic and draws `assets/figures/stepanov.svg` (AI & discovery) |
| `tools/draw_verner.py` | draws `assets/figures/verner.svg` (AI & discovery) from the verified order-100 tableau modulo 1,000,003. See the script for the replay commands. |
| `tools/method_metrics.py` | computes coefficient sizes, node ranges and principal error norms for the six methods compared at orders 12–14 |
| `tools/draw_before_after.py` | draws `assets/figures/before_after.svg` (home page) from the dated record in `figures/history/`; stops if its current state differs from `_data/bounds.json` |
| `tools/build_structure.py` | writes `structure.md` from `figures/structure/README.md` (neutral wording, site links); **generated**, do not edit `structure.md` |

## After a change to README.md, FINDINGS.md or the figures

    python3 docs/tools/build_data.py            # regenerate the data and copies
    python3 docs/tools/build_structure.py       # regenerate structure.md after a change to figures/structure/README.md
    python3 docs/tools/build_data.py --check    # exit 1 if anything is out of date
    python3 docs/tools/draw_before_after.py     # after a change at orders 1 to 20 (also add the event to figures/history/)

The numbers come from the tables of `README.md` (parsed by `figures/stage_bounds.py`), `figures/lower_bounds.txt`
and the construction count in `figures/stage_bounds.py`. The only hand-written data are the short source texts, the
FINDINGS items and the file paths in `SOURCES_UP`, `SOURCES_LOW` and `DIRK_UP` at the top of the script, the DOIs
in `DOI` and `TEXT_LINKS`, and the Lean theorems in `LEAN` (linked from the page Lower bounds; the script finds their
lines). The script
stops if they disagree with the README tables, if a linked file is not tracked by git, if a cited FINDINGS item does
not exist, or if `FINDINGS.md` has more items than `LAST_FINDINGS` (then update `AS_OF` and `LAST_FINDINGS`, and
check whether a page needs new text). A new record method needs a new entry in `SOURCES_UP` (or `DIRK_UP`).

The text of the pages is written by hand: when a result changes, check the pages that mention it
(`grep -l` for the order or the FINDINGS number). The pages present the best known results, whoever found them;
results of this repository are credited as "high-order-RK-AI (2026)", and how they were obtained and checked is left
to the linked record.

## Local preview

    jekyll serve -s docs -d /tmp/site --baseurl /high-order-RK-AI    # then open http://localhost:4000/high-order-RK-AI/
