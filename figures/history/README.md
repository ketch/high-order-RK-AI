# History of the bounds on the number of stages, as an animation

`stage_bounds_history.mp4` (H.264, 1280 x 720, 30 frames per second, 128 s) shows how the bounds on the
number of stages of explicit Runge–Kutta methods developed, from Kutta (1901) to the repository high-order-RK-AI (2026-12-15),
at orders 1 to 41 (the orders of `../stage_bounds.svg`; the range of orders shown ends at the largest order with a known method).
Each frame shows only what was known at its date, in the categories of `../stage_bounds.svg`: lower bound
(blue), best numerical methods whose existence is not proved (green), exact methods (orange; hollow squares:
methods stated by D. K. Zhang and not checked in high-order-RK-AI). Dashed lines, in the style of
`../stage_bounds_large.svg`, are bounds given by formulas for every order (the newest of each kind, from the time
it was found); they are clipped to the axes, which do not zoom out for them; the legend calls them "global lower
bound" and "global upper bound (construction)". The points and curve segments that a result changes are
highlighted (a ring on each point and a wide pale line along the changed part, or along a new dashed curve), at full
strength for 1 s and then fading out over 1 s; while the highlight is on, the authors' names (from `labels.csv`)
are shown in the plot next to it, placed so that they avoid the legend, the curves and each other. A change that
is outside the axes when it is found is highlighted when it first comes into view (after a later zoom); one that
never comes into view is not highlighted. The legend has no background; its text has a thin white outline. The 2026 results of Zhang and of Moenius are labeled
"Zhang (AI)" and "Moenius (AI)" (user's instruction; the column `from` of `labels.csv`); Zhang's earlier results "Zhang". By the user's
instruction (2026-12-09), results of high-order-RK-AI are labeled by the AI model: "Astra-6.2" for the results of
ChatGPT (`who` = "ChatGPT, for high-order-RK-AI") and "Opus 5.5" for all others (every commit of high-order-RK-AI is
co-authored by Claude Opus 5.5); the lower bound 25 at order 14 (FINDINGS 265), ChatGPT's case split completed and checked
by high-order-RK-AI, is labeled "Astra-6.2 & Opus 5.5". Before 2026, each change stays on screen for at least 2 s before the next change
appears (the frame before the next change is held longer; not applied in 2026). One caption line is shown at a
time: that of the newest result. The axes zoom out (or in) smoothly when the range of orders or stages changes (the top of the y-axis never moves
down);
time stops during these transitions. Results of high-order-RK-AI count from the time they were recorded in
`FINDINGS.md`, before they were public. The last frame agrees with `README.md` and `../lower_bounds.txt`
(the script checks this and stops otherwise), and so with `../stage_bounds.svg`, which is drawn from the same table. After the last frame the axes zoom out to order 150 and 800 stages (same
data), so that the dashed bounds for every order (growing like p^(3/2)) can be compared over a larger range; in this
closing picture (held for 6 s) each dashed curve is labeled with its author and formula (column `closing` of
`labels.csv`), written along the curve (the name in black, the formula in the curve's color). Moenius's explicit upper bound 201 p^{3/2} is never drawn (at orders up to 41 it would show only as a stub at p = 1);
in the closing picture his asymptotic upper bound (4/3)p^{3/2} + O(p^{5/4}) is drawn (the remainder is not quantified, so the
curve is not a bound at each finite p; see `SOURCES.md`). The authors' names have no leader lines; the highlight
rings mark the points.

Files:

- `events.csv`: one row per result and order (date, kind, order, stages, source, confidence, caption, hold).
  All numbers, dates and captions of the animation come from this file.
- `formulas.csv`: the bounds given by formulas (lower bounds and constructions for every order): expression in p
  and q = ⌊p/2⌋, range, date, legend label, the formulas it replaces, source.
- `labels.csv`: the short author names shown in the plot, for each value of `who` in `events.csv` and each formula
  of `formulas.csv`, and the texts next to the dashed curves in the closing picture. Presentation only.
- `schedule.csv`: the frame schedule, zoom speed, caption duration, highlight duration, the minimum time between changes before 2026, the closing zoom (range,
  duration, hold) and the still frames.
- `SOURCES.md`: how the dates were found, which rows are uncertain, and papers that were not available.
- `make_animation.py`: reads the CSV files and writes the MP4 and the stills.
- `stills/`: nineteen frames as PNG, for a quick look (including the closing picture, `still_final_zoom.png`).

## Regenerating

    python3 figures/history/make_animation.py --stills-only   # stills only, about 1 s
    python3 figures/history/make_animation.py --jobs 2        # stills and MP4; needs ffmpeg

Requires matplotlib (tested with 3.6 and 3.10) and, for the MP4, ffmpeg with libx264 (not installed on the
laptop; the MP4 is rendered on the workstation, about 2 minutes with 2 processes and well under 1 GB). The MP4 is written in a
temporary folder of PNG files and then encoded.

## Frame schedule (times in UTC+3)

| period | one frame per | seconds per frame | duration with holds and zooms | starts at |
|---|---|---|---|---|
| 1901 to 2025 | year | 0.1 | 39 s | 0 s |
| January to October 2026 | month | 0.2 | 2 s | 39 s |
| 2026-11-01 to 2026-12-02 | day | 0.2 | 14 s | 41 s |
| 2026-12-03 01:00 to 2026-12-07 12:00 | hour | 0.067 | 11 s | 55 s |
| 2026-12-07 12:20 to 2026-12-09 06:00 | 20 minutes | 0.067 | 32 s | 66 s |
| 2026-12-09 07:00 to 2026-12-15 17:00 | hour | 0.067 | 22 s (with the 2-s hold of the last frame) | 97.5 s |
| closing zoom to order 150 and hold | | | 8.5 s | 119.3 s |

The frame of a year shows everything published in that year or earlier. When a result with a caption appears,
the frame is held for `hold_s` seconds (0.4 to 1.7 s, at most 3 s per frame in all);
the caption stays on screen for 3 more seconds unless a newer caption replaces it. The last frame is held
for 2 s, followed by the closing zoom (2.5 s) and the closing picture (6 s).
