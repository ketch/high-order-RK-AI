# Lower bound analyzer, second session: interim handback (2026-12-03, about 11:00)

Saved by the manager from the agent's report, because NOTES.md Section 10 does not yet record the
weight-spectrum finding or the job list. Notation as in NOTES.md; $\mathcal G(\omega,h;N,k)$ is a
generalized scheme (k stages, free innermost vector d, right function h, words up to length N);
F(n,p,s) means "every point of Sp$_n$(p,s) has $c_s=1$". Every msolve result is "empty mod p" until
certified.

**Status.** (A') = F(1,7,9) is not closed. Its branch systems are running; no new emptiness result
yet. No new mathematical obstacle, only computational cost.

## Done
1. `gengen.py`: generator for generalized schemes (free d, polynomial $\omega$ and $h$ with possibly
   unknown coefficients, optional $d=c$, gauge fixing, extra/saturation polynomials, `satlast` for
   msolve's f4sat `-S`). Fully expanded output, asserts no parentheses. In RK mode it matches
   `genweight.py` term by term (32/32 equations).
2. NOTES.md Section 10 [proved]: right two-kill lemma in general form (if $h\not\propto t^{\deg h}$ then
   $h$, $Jh$, $th$ are independent; reflection of Lemma 4), so a point of $\mathcal G(\omega,h;N,k)$
   gives one of $\mathcal G(\omega,h';N-1,k-2)$ on stages 3..k with $h'\ne0$.
3. [judgment] The earlier msolve segfaults were most likely failed allocations under `ulimit -v`
   (virtual-memory cap; e.g. 23.4 GB virtual at 19.9 GB resident), not msolve bugs. New jobs use
   `systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0`. Saturations ($c_9\ne1$, $b_9\ne0$,
   $\alpha\ne1$) now use f4sat (`-S`, prime 1073741827), checked on a toy example.
4. [numerical] **Weight spectrum.** The weights $r\in(1-t)\mathcal W_2$ for which G(r; 5,5) has solutions
   appear to form a finite set. With $r\propto(1-t)(t^2+q_1t+q_0)$, 31 solutions from 200 LM starts
   gave five weights: $(q_0,q_1)=(1/7,-1)$, $(2/7,-8/7)$, $(5/14,-5/4)$, and an irrational pair
   $(0.08634,-0.67267)$, $(0.41366,-1.32733)$ (their $q_0$ sum to 1/2, their $q_1$ to $-2$). If this
   set $R^*$ is finite over $\mathbb C$, the generic (A') branch G($(1-t)(\alpha-t)$; 6,7), $\alpha\ne1$,
   splits into finitely many cases, each adding equations linking $\alpha$, $c_7$ and $y:z$.

## Jobs started about 10:50 (workstation, `~/rk_lowerbound/ms/`)
| job | CPU | note |
|---|---|---|
| `gfa_6_7_S` (generic branch, f4sat) | 0 | 32 GB cgroup, 4 h timeout |
| `A79_gamma_S` (f4sat) | 44 | 32 GB cgroup, 4 h |
| `A79_beta_S` (f4sat) | 48 | 32 GB cgroup, 4 h |
| `spec_5_5_1mt` (exact weight spectrum, eliminating the 14 block variables) | 49 | 32 GB cgroup, 2 h |
| `gfa_6_7_p` (older, mod 65521, `ulimit -v` 31 GB) | 3 | 3 h timeout; may hit its virtual cap |

Outputs `<name>.out`; summaries `runS_summary.txt`, `runE_summary.txt`, `runms_summaryC.txt`.

## Next steps
1. If f4sat returns [1] on `gfa_6_7_S`, `A79_beta_S`, `A79_gamma_S`: (A') is empty mod p; apply the
   same scheme to (A) = F(1,8,11) (`gfa_7_9`, the (8,11) β/γ systems; Section 8).
2. If they run out of memory: get $R^*$ exactly from `spec_5_5_1mt`, then add $r_u\in R^*$ to the
   generic branch.
3. Fallback: Butcher-style single-monomial identities from paired left/right kill vectors (to be
   written into Section 10).

**Feasibility [agent's judgment]:** (A') about 40-50% within a day of compute; (A) about 25%.
