# Certifying the order-11 methods (order-11 certifier agent, 2026-12-03)

Status: the high-precision refinement is done (numerical). The rigorous existence proof is NOT done.

## Notation
(p, s) = (order, stages). X_k = A c^(k-1) - c^k/k (C-defect vectors). eta_m = A^T(b o c^m) - b o (1 - c^(m+1))/(m+1)
(D-defect row vectors). "Key": a scalar b^T(mu) or eta_m^T(mu) in the normal form of reduce.py.

## Results
1. **The full order-condition system is ill-conditioned [numerical].** At rad21_k23 (newton_mp.py, Arb and mpmath at
   80-100 digits, refined point from refine_all.py), J (3047 x 231) has 194 singular values >= 2e-5, then 5 tiny
   nonzero ones (5.9e-12 down to 2.6e-14), then 32 at <= 6e-21.
   - Gauss-Newton with rank 194 stalls at max|r| = 3.8e-23 (ref_k23.log, nm2_k23.log).
   - With rank 199 the residual rises (to 1e-18).
   - The other candidates behave the same way.

   So a square subsystem of the raw order conditions has a condition number of about 1e18.
2. **The structured system converges [numerical].** reduce.py and build_G.py write each order condition, on the
   design's structure, as a Q-linear combination of 231 keys. All keys vanish individually at the methods.
   G = stage-order atom equations S0 + eta zeros S1 + B(11) + the keys:

   | method | equations | unknowns (after pattern zeros) | rank | local family dimension | smallest kept singular value |
   |---|---|---|---|---|---|
   | rad21_k23 | 414 | 185 | 166 | 19 | about 1e-8 |
   | rad20_k10 | 406 | 167 | 154 | 13 | about 1e-8 |

   refine_G.py (chord least squares in Arb, 150 digits) converges linearly:
   - rad21_k23: max|G| 1e-132; independent rkfast tree recursion gives all 3047 conditions <= 3.3e-128.
   - rad20_k10: max|G| 6e-135; all 3047 conditions <= 1.2e-131.

   Order 12 fails (float, max residual 173 and 16.7). The points are stored in
   search/solutions/s21_p11_rad21_k23_hp130.txt and s20_p11_rad20_k10_hp130.txt (removed 2026-12-12; see realization/cleanup/METHODS.md).
3. **The stage-order side of the proof is exact [proved, via exact RREF over Q in reduce.derive_zeros].** It gives
   100 atom equations with rank 88. The 12 dependencies are exact: on rows >= 10, A(A X3) = X3_3 * (A a_.3) and
   A(A(A X2)) = a_32 X2_2 * (A a_.3) are proportional.
4. **The remaining gap is the D side.**
   - The eta zeros (72 equations, rank 43) and the row-side zero declarations that explain 184 of the 231 keys
     (101 equations, rank 57) are heavily dependent.
   - B(11) adds only 6 to the rank.
   - 47 keys need node-cluster sums. eta_1 sums to zero on every node cluster ({10,16,17}, {11,18}, {12,19},
     {13,20}, {14,15} at k23; to 1e-61), as in Stepanov's ETNA 63 (2025) Sec. 5.

## Plan to finish
- Write the dual (column-wise, co-stage-order) version of derive_zeros, with cluster-sum relations and node
  equalities as structure, until an independent G' with |G'| = rank and an exact proof that G' = 0 implies G = 0
  are obtained.
- Then fix the other variables at dyadic values and run Krawczyk in Arb on G'. With a conditioning of about 1e-8
  and the 130-digit points, this last step is routine.
- Alternative: construct the method family explicitly, as in Stepanov Sec. 5 (closed-form opening and linear row
  and column solves), so that the dependencies hold by construction.

## Files
- reduce.py: normal form, supports, and derive_zeros.
- build_G.py: the system G, its evaluation for float, complex or Arb arguments, and complex-step Jacobians.
- refine_G.py: structured refinement and the independent check.
- refine_all.py, newton_mp.py: full-system refinement and spectrum (diagnostics).
- Logs: ref_k23.log, nm2_k23.log, rg_k23.log, rg_s20.log. Refined points: rg_k23.json, rg_s20.json.
