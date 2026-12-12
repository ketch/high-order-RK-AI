# Notes of checker A for `realization/effective_order/seff7_search/` (2026-12-12)

The results, verdicts and numbered corrections are in `CHECK.md`; this file only records method and status.
Labels as in `CHECK.md` ([P], [X], [N], [H], [Q]).

- Method: read the author's code; ran the author's `eo7.jl` residual unchanged (only its `using` line reduced) at 20 test
  points and compared it with my own composition code (`fo_check.py`, no shared code with `eob.py`) [N]; recounted all
  logs with my own parser (`recount.py`, `pairs_by_res.py`, `cont_recount.py`); classified every refinement output
  with the author's `classify.py` and with my own stricter criterion that recomputes each real refined method's
  residual in mpmath (`classify_a.py`); computed matched-control power bounds (`power.py`).
- Data: workstation folder `rk_seff7_search` read only (copied); no workstation computation was run by this check.
  The K16/K17 complex refinement outputs (finished 01:01, 2026-12-12) are copied to `logs/`.
- Status: finished. No method was found or stored (nothing in a `methods/` folder).
- Open (suggestions, not done): a (7, 7) search with a prescribed repeated node c_i = c_j and the barrier on the other
  pairs (repeated-node (8, 7) methods exist, CHECK.md Section 1.4); a matched control for B1; refinement of the other
  165 K17 candidates; a control whose solutions are isolated (e.g. (8, 7) with two tableau entries fixed) to test the
  premise of the power argument.
