# Check B of `../cgpt_count_bound/CLAIM.md`: notes

Results, with labels, are in `CHECK.md`. In short: claims 1-4 are correct; claim 4 (the triangular-front
refinement of `../../nonlinear/PROOF.md`) is proved in CHECK.md 3.1-3.5 with the details PROOF.md leaves out, and
supported by builds tested exactly over Q (p <= 20), on all rooted trees modulo a prime, and by power series modulo a prime.

## How to reproduce

All programs are pure Python 3 (numpy for the tests modulo P). Run in `code/`.

    python3 counts.py 20000 1000000                       # claims 1-3; about 15-20 minutes on one core
    python3 construction_cmp.py A B                       # construction(p) of figures/stage_bounds.py, p = A..B
        # (slow for large p: the 12 pieces of 2001..20000 in logs/construction_cmp.log took minutes each)
    python3 run.py VARIANT FREEKIND PMIN PMAX NTREE SPMAX SEED
        # VARIANT written|refined, FREEKIND generic|eval; tree test to order p+1 for p+1 <= NTREE,
        # series test for p <= SPMAX; seconds per order up to p = 40, about 15 minutes at p = 100 (series)
    python3 qrun.py VARIANT FREEKIND PMIN PMAX OUTDIR [H] # over Q; spancheck (../tools/spancheck/) for p, p+1
        # and a perturbed tableau; H = height of the random rationals (20 for p <= 15 in logs/q_*.log without
        # "hi2"/"hi3", 1000 otherwise). Spancheck takes minutes for the multi-megabyte files at p >= 16.

The logs in `logs/` were made on the workstation with the commands listed in `logs/README`.
`logs/v1/` holds the first runs of the tree and series tests, made with the same construction code before a change
of the front statistics that are printed (the format of the "fronts" field); their results are the same.

## Open

- Nothing in the claims. The linear coefficients 7/2 and 3 are sharp for these two counts (CHECK.md 1.4), so a
  smaller linear term needs a different construction (for example the endpoint without free stages of
  `cgpt/lower-bound-slack-constructions.md`, 847 stages at p = 100, which was not checked here).
- The rational builds use small random choices; a choice is occasionally not generic (equal nodes, pi(1 - ct_s) = 0,
  a zero entry of rho), and the builder then retries with another seed. The proof says such choices form a proper
  algebraic subset; the builds do not test that statement beyond this.
