# rkn_order10_a: checker A of `realization/rkn/order10/NOTES.md`

2026-12-11. Result and details: `CHECK.md` (verdict: holds, with two small corrections to Section 6 of the notes).

Files:
- `rknchk.py`: SN-tree generation from HNW I Section II.14, order-condition residuals, tree-free local-error series
  check, structural checks (used stages, S-reducibility partition, nodes, FSAL defect).
- `run_checks.py`: driver (`count`, `controls`, `targets`); outputs `count_out.txt`, `controls_out.txt`,
  `targets_out.txt`.
- `extra_checks.py` (simplifying assumptions, equal nodes, 1639 vs 2883) -> `extra_out.txt`; `gscaled.py`
  (gamma-scaled residuals) -> `gscaled_out.txt`.

All runs are on the laptop, a few seconds each, 150-digit mpmath. No workstation jobs; cores 38 and 39 were not used.
No new methods were found (none stored).
