# Notes, checker A of `realization/parallel/lower/NOTES.md`

Date: 2026-12-11. The results, the verdict and the reproduction commands are in `CHECK.md`.

- Proposition 4 (linear order p = R(R+1)+2 in p + 2R - 2 steps on R processors): holds with corrections [P]; built
  independently and verified for R = 1..10 modulo two primes other than the note's [M] (`pipeline_check.py`).
- Observation 5 (depth-robust lower-bound arguments are capped at O(p^{1/2}) for linear problems): correct as an
  implication [P]; the classification of the project's tools is a reading [H], with one imprecise remark.
- Open dependency: for general R, z_s != 0 rests on the section "z_s != 0 [P]" of `../quadratic_construct/CHECK.md`,
  which its author marked as needing a second reader; not checked here.
- Not checked: Lemmas 1-3, Section 4.2, Section 5 of the note.
