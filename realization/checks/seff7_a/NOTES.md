# Checker A of effective_order/seff7/NOTES.md: notes (2026-12-11)

The results, with labels, are in `CHECK.md` (verdict: holds with corrections). This file only lists what is open.

- No methods found here: the confluent (7, 7) points are not Runge-Kutta methods (CHECK.md, part (c)), so nothing is
  stored in `methods/`.
- Open: entry 42 of `data/newton_s7p7_confluent.sol` (start 84) neither refines with c_2 free nor with c_2 = 0 fixed
  (residual 1.1e-14 / 1.3e-14, c_3 = -1.9e-7); it may need c_3 = 0 fixed as well (a triple node). Not pursued.
- Not checked here (outside my assignment): the real searches of NOTES.md Sections 1 and 3.1 beyond entry 52, the
  msolve runs of Section 4, and the family counts of `famcount.py`.
- Reproduction: see the end of `CHECK.md`. Workstation folder `rk_chk_seff7_a` (all jobs finished; PIDs in
  `runs/pids.txt` there).
