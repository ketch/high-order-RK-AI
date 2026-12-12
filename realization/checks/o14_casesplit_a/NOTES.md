# Notes: check A of the reduction in `cgpt/order14-24/README.md` (order 14, 24 stages)

Date: 2026-12-12. The results, with labels, are in `CHECK.md`; this file only records method and what is open.

**Method.** Sections 6-9 re-derived by hand, step by step, against the quoted inputs (read in
`realization/one_more/order14_proof/NOTES.md` §4 and `order14_proof7/NOTES.md`). Own SymPy code (`code/`, laptop,
each run under one minute and under 0.3 GB) recomputes the small exact statements independently of the author's
code: the Section 6 gcd table and coupling ranks, the Section 7 rank-five shapes and partner kernels, the Section 8
curve P_m, the {0,1} pair, the I-beta valuation-two gcd, five of the opposite-state eliminations of Section 8, and
the Section 9 identities. The author's Section 1-9 programs were rerun on a copy on the workstation
(`code/rerun_toplevel.sh`); see `CHECK.md` §6 for the comparison with `checks.log`.

**Open.** See `CHECK.md` §1 (correction 2: three I-alpha B-B pairs rest on unchecked one-prime closed systems; the
A2 one-end chart exclusions in `interior/` are unchecked) and §7.

No methods were found or stored (this is a nonexistence check).
