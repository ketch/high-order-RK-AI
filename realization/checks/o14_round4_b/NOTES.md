# Notes (checker B, order 14 / 24 stages, ChatGPT round four)

The full report with verdicts, methods, results, logic and reproduction is `CHECK.md`. Summary:

- [M] With our own code (Groebner-basis fibres, factor fields, own cut formulas), at the new primes
  2,147,483,629 and 1,073,741,789 and all 20,100 nodes 2..20101: the mixed same-point norms have full degree
  11,885 and gcd w^240; the regular norms have full degree 20,010 and gcd w^833 (w-1)^833; separate norms and
  their gcd patterns agree with round4.md and our finish notes; same-end positive control recovers NQ.
- [M] At 1,000,003 our node values agree with the finish values (ChatGPT's fibre routine) up to one constant
  per quantity at 1,200 nodes.
- [X, P, M] Reflection: exact invariance of the eight forms; Psi^reg_z(1-w) = z^40 Psi^reg_{1/z}(w) mod p.
- [N] Endpoint orders at w = 0 by high-precision tracking of all 40 sheets to |w| = 1e-8: totals 240 and 833,
  every sheet above the table's lower bounds, the minima in the table attained exactly.
- [P] The exclusion logic is correct; the endpoint multiplicities are essential (they turn the modular gcd
  bound into an exact characteristic-zero statement). Exactness of the endpoint orders rests on ChatGPT's
  exact computation, confirmed here numerically only.
- Open: the seven B–B pairs; exact independent rederivation of the endpoint orders.
