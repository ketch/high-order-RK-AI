# Checker A of game_search2: notes

Date: 2026-12-11. The results, labels and the verdict ("holds with corrections") are in `CHECK.md`.

Summary:
- [X] The lifted systems at k = 8, 9, 10 (20, 24, 28 stages) are admissible at k with dim E_k = number of stages and
  A eta = C eta, exactly over K (degree 10, 6 real embeddings) and L = K(s) (a field of degree 20; D > 0 at all 6 real
  embeddings of K). So N(8) <= 20, N(9) <= 24, N(10) <= 28 for real systems. Own verifier, with negative controls.
- [X] op20.json is the E20 opening: orders 1,2,3,4,4,5,5,6,6,7,7,8,8,9 after the start stage, u_7, u_8, u_9 = 2, 5, 8.
  [M] Its reduction modulo P = 2147483579 is legitimate and has the same orders and dimensions.
- [M] The stored plays give 33 stages at k = 11 and 38 at k = 12 (verified modulo P with own code), and replay to the
  same counts modulo two further primes each.

Reproduce: `run.sh` (header lists the files to copy into a scratch folder; about 10 minutes on one core; the k = 10
negative control `ctrl.py` on row n/2 does not finish in 15 minutes and was stopped).

Open: nothing for the claims checked. The [M] values at k >= 11 still need a lift to characteristic 0 with real nodes
(towers of quadratic extensions or a cubic field, and layer moves in env_q.py), as the notes say.
