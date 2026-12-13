# Notes: second check of FINDINGS 215 (c), A2 common quartic / common quartic

Results, labels, method, reproduction and limits are in `CHECK.md` (this folder). Summary:

- [P, X, M] The eleven-generator system has no common zero over the algebraic closure of Q, given the quoted A2 setup.
  All decisive quantities recomputed with own code: degree-910 norm and gcd A^10 B^2 at two new primes [M] with a
  stated lifting argument; reflection [P, M]; exact charges 2, 2, 8 [X]; endpoint gcd and per-root exclusions [X];
  finiteness of the central fibres for w != 0, 1 [X] and generic constant-section multiplicities [X] (previously quoted).
- Explicit cofactor certificate: not obtained (Macaulay degree <= 8 modulo a prime contains no certificate; Singular
  std/lift modulo 32,003 did not finish).
- Open: nothing inside claim (c); the A2 setup (necessity of the eleven equations) remains quoted.
