# Screen of Stepanov-type (13,9) designs (2026-12-03)

Run by the "Stepanov approach" session; summary recorded by the manager session from its report.
Code: `search/designs.py`, `search/structured2.py`, `search/screen.py`, `search/followup2.py`.
Raw logs (not committed) are on the workstation in `~/rk_search/screen_lob30`, `screen_lob30_rest`,
`fu2` and `fu2_noflags`.

## Design family

All designs have 13 stages and target order 9:
- opening stage orders 1, 2, 3, 3, 3;
- stage order 4 at the weighted stages;
- weights on the 6-point Lobatto nodes, with two of the four interior nodes used twice (two
  counterpoised pairs, in Stepanov's terms).

There are 1080 orderings of the nodes. The search was random-start Levenberg–Marquardt, 30 starts
per design.

## Results

- 1079 of 1080 designs screened. **No solutions.**
- Design 2,2,4,1,3,1 was not screened: it crashes every time with an SVD convergence failure inside
  the solve that finds a consistent starting point.
- For 50 designs, no point satisfying the structural constraints was found in 20 attempts. That does
  not show none exists.
- The best near-misses have largest residuals of $8\times10^{-8}$ to $4\times10^{-7}$ (for example
  sequences 122443, 142314, 124413), mostly with coefficients between 300 and $4\times10^5$.
- 16 long follow-ups of the best near-misses all stopped on the step tolerance, with final residuals
  of $2\times10^{-8}$ to $5\times10^{-7}$ and coefficients of 235 to $4\times10^5$. **None converged.**
  This looks like drift toward infinite coefficients or a stall near a degenerate limit.

## How much this rules out (corrected by the manager)

The same search finds Stepanov's (15,10) design in about 1 of 150 starts. At that rate, 30 starts
miss a solvable design with probability $(149/150)^{30}\approx 0.82$; they find it with probability
about 0.18. (The session's report had these the other way round.) So the screen is **weak
evidence** against each individual design. Even 300 starts per design would miss with probability
about 0.13.

The reduced (Khashin-assumption) search found 13-stage order-9 methods (commit 3fbb8b4), so 13
stages are reachable by other designs. The failure here concerns this design family at this effort.
