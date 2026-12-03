# Can one prove that no 12-stage explicit RK method of order 9 exists? (2026-12-03)

The assessment below was written by a subagent. I checked it afterwards; my notes are marked **[check]**.
Scratch files: the agent's are in the session scratchpad under `feas/`, and my rechecks are under
`feascheck/`. Neither is in the project.

## Verdict

- No published argument comes close. Butcher's 1985 induction gives $(8+n, 10+n)$, which at
  $p=9$ is $(9,11)$, not $(9,12)$. Ruling out $(9,12)$ would be the first case of a new barrier,
  $s\ge p+4$.
- The most promising route is a computer-assisted case analysis over $\mathbb C$: modular and then
  exact Gröbner bases on reduced systems, with case splits proved by hand. The case-split bookkeeping
  would use Stepanov's Q/D conditions or Khashin's filtration.
- The agent's subjective probabilities:
  - about 10% for a complete proof with about a person-year of effort;
  - about 35–50% for a conditional theorem: no $(9,12)$ method under C(2) at stages $\ge3$, D(1)
    and $b_2=0$.

## Checked facts

- **Not every known method of order $\ge 6$ has $b_2 = 0$.** This corrects a premise I gave the agent,
  which I had taken from Zhang's thesis. Khashin 2009 (preprint, Examples 4.1 and 4.2) prints two
  7-stage order-6 methods with $b_2\approx-0.047$ and $b_2\approx-0.503$.
  - **[check]** I verified both independently, in exact rational arithmetic on the printed
    18-digit coefficients:
    - the order-6 residuals are at most $2\times10^{-16}$;
    - the D(1) defect is at most $7\times10^{-18}$;
    - $c_7 = 1$;
    - C(2) fails, with defects $4\times10^{-3}$ and $0.36$.

    So D(1) and $c_s = 1$ hold in these examples, but $b_2 = 0$ and C(2) do not.
  - All $(7,9)$ and $(8,11)$ examples in Khashin 2009 have $b_2 = 0$.
- **Small barriers hold over $\mathbb C$ (msolve 0.11).**
  - $(5,5)$ (17 equations, 15 unknowns) and $(6,6)$ (37 equations, 21 unknowns) have no solutions
    over the algebraic closure, both mod 65521 and in characteristic 0.
  - Controls: $(4,4)$ is positive-dimensional, and $(4,3)$ is empty.
  - **[check]** I reproduced all of these with my own system generator (tree code from
    `mp_type.py`), using 2 threads; $(6,6)$ takes 2.5 s.
  - Whether msolve's characteristic-0 "no solution" answer is a certified computation was not
    established. A proof would want an exactly checked certificate.
  - **[check]** The agent wrote that "the first two barriers hold over $\mathbb C$". That overstates it:
    $(5,5)$ and $(6,6)$ are both instances of the *first* barrier, $s\ge p+1$. The first instance of
    $s\ge p+2$ is $(7,8)$. That run had not finished after 9 minutes (at degree 8 the Gröbner matrix
    was $213{,}019\times7{,}136{,}786$, using 3.4 GB) and was stopped to free the laptop.
- **Butcher 1964 ($(5,5)$ impossible).** The proof is a nested case analysis on defect vectors (for
  C(2), C(3) and D(1)) with Vandermonde-type arguments. It includes a positivity lemma and identifies
  Radau nodes $(6\mp\sqrt6)/10$.
  - **[check]** The Radau nodes appear in the text.
  - **[check]** Butcher's own remark is more cautious than the agent's summary. Case 1.1 "generalizes
    almost immediately", but "cases 1.2 and 2 as they are handled here do not generalize in the same
    sort of way".
- **Not accessible to the agent:** Butcher 1965 (Math. Comp., AMS 403), Butcher 1985 (BIT, paywalled),
  Butcher's 2009 CAMQ paper, Butcher's books, and Hairer–Nørsett–Wanner I. These hold the proofs of
  $s\ge p+1$ (general $p$), $s\ge p+2$ and $s\ge p+3$. This is the biggest gap in the assessment.
- **System sizes.**
  - Full $(9,12)$ system: 486 equations, 78 unknowns, degree up to 9.
  - Eliminating $b$ (it enters linearly) leaves a rank condition: 474 conditions on 66 unknowns.
  - The reduced chart in `search/reduced.py` has $10+36+11=57$ unknowns, but it assumes C(2), D(1),
    $b_2=0$ and Khashin's level 3.
  - **[check]** These counts are right.
  - A degree-10 SOS certificate in 78 variables needs about $\binom{83}{5}\approx2.9\times10^7$
    monomials, so that route is out.
- **Near-misses also occur where no method exists.** Least squares on the provably empty $(5,5)$ system
  gives residuals of $4\times10^{-5}$ to $7\times10^{-4}$, with coefficients drifting to infinity
  (40 starts). So the near-misses in the $(9,12)$ searches do not distinguish feasible from infeasible.

## Routes, as rated by the agent

| route | rating | main obstacle |
|---|---|---|
| (a) Butcher-style forcing of structure ($c_s=1$, D(1), $b_2=0$, C(2)) then reduction | low by hand; medium as the case-split layer for (c) | $b_2=0$ and C(2) are already not forced at $(6,7)$; the case tree grows quickly |
| (b) Khashin type: show $\sum r_k\ge12$ at order 9 | low as a standalone proof | needs $r_k\ge2$ on 4 of 8 levels; no source rederives even $s\ge p+1$ this way. Test: reprove $(5,5)$ and $(6,6)$ as "type $1,\dots,1$ impossible" |
| (c) Gröbner bases on reduced systems | medium for the conditional result | a direct Gröbner basis for $(8,10)$ or $(9,12)$ looks out of reach |
| (d) SOS / interval certificates | very low | size; an unbounded domain; near-misses at infinity |
| (e) complex infeasibility, then (c) | the recommended starting point | untested for $(7,8)$ and $(8,10)$ |

## Recommended first steps

1. Calibrate on the known barriers $(7,8)$ and then $(8,10)$ over $\mathbb C$, with msolve mod $p$
   on the workstation, using at most 16 threads.
   - If $(8,10)$ has no complex solutions and the run finishes, there is a working pipeline one step
     below the target.
   - If $(8,10)$ has complex but no real solutions, the outlook drops sharply.
2. Test a conditional $(9,12)$ theorem on the 57-unknown reduced chart, with $c_{12}=1$ and Khashin's
   2-transformation (2014, Thm 4.6) removing $c_2$.
3. Remove the assumptions branch by branch: prove forcing lemmas where possible, and otherwise run
   the complementary branches as separate Gröbner computations.

**Milestones.**
- An exact certificate that $(8,10)$ is empty over $\mathbb C$, which would independently reprove
  Butcher 1985.
- Then the conditional $(9,12)$ theorem.

**Main risk.** The case tree blows up, or $(9,12)$ turns out infeasible only over $\mathbb R$.
