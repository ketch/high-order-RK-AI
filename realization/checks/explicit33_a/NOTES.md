# Notes: check A of the order-33 methods (realization/explicit33)

Date: 2026-12-11. The results, labels and verdict are in `CHECK.md`. This file explains how to reproduce them and what is
left open.

## Reproduce

You need python-flint 0.9.0 and Python 3. Each tree run takes 1 to 15 minutes on one core, and at most about 9 GB.
`corejob.sh CORE jobsNN.txt` runs a job list on one core, using taskset and a 16 GB systemd scope. Logs go to `logs/`.
Paths to the methods in the job lists are relative to a folder that holds copies of the method files in `methods/`.

    python3 chk33.py ../../../search/solutions/s122_p33_exactA33t_1.txt --full 16 --rand 3000 --omin 15 --omax 34 \
        --seed 1401 --prec 1400 --nokappa --stageorders --out logs/main_t1d      # main run (jobs14.txt)
    python3 chk33.py FILE --full 17 --nokappa --stageorders --nostruct            # all trees through 17 (jobs14b.txt)
    python3 series33.py FILE --L 35 --prec 1400 --seed 1                           # series test (seeds 1-3)
    python3 rows33.py FILE --log logs/main_t1d.log                                 # row scalings, stage orders
    python3 cmp33.py logs/ctl_t1d_rp110_1_trees.txt logs/ctl_t1d_base_trees.txt    # per-tree comparison (gunzip first)
    python3 ranrut_test.py                                                         # sampler uniformity

The control runs are in `jobs15b.txt`, `jobs16b.txt`, `jobs16c.txt`, `jobs15c.txt`, `jobs16d.txt` and `jobs17b.txt`
(perturbations, rounding, random perturbation at the 110th digit, exact arithmetic, 2000 bits, the 115-stage control).

## Open

- Orders 18-33 were tested only on samples and by the series test.
- The defects of about 1e-64 to 1e-59 at orders 20-23 (A33t_1d) do not come from the stored digits (CHECK.md Sec. 4).
  Their source in the author's pipeline was not examined.
- Existence of an exact method near the decimals is not addressed.
