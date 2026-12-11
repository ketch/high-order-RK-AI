# Checker B for `realization/effective_order/seff6` (2026-12-11)

The results, labels, verdict and reproduction are in `CHECK.md`. In brief: verdict **holds**. There are two small
corrections to the text: the free normalization of the processor is e_theta·d, not d·e_theta, and the
"distance" column counts only the free coordinates.
- [I] Own Krawczyk tests (python-flint, own code, two formulations) certify zeros inside all four of the author's boxes.
- [I] With my own fixed coordinates, all four cases are certified again. The four new methods are in `methods/`.
- [I] The negative controls fail as expected.
- [I + X + P] The certified methods have effective order exactly 6, 6, 7 (linear problems) and 8 (linear problems).

Open: nothing from this check. The author's Section 6 (11 stages, order 9, linear problems) was not examined.
