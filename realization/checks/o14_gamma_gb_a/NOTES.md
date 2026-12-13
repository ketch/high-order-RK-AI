# Check A of the Gb certificate: how to reproduce

Date: 2026-12-13. Verdicts and labels: `CHECK.md`. Notation as there.

## Results [X] (own code)

- `sp_derive.py` (SymPy, laptop, 2 s): the rank condition rank(g, tg, Jg, mJq, tb) <= 4 solved without Groebner
  bases. For k·cubic != 0: p != 0 forces p = P/d, s = S/d (d != 0), and p = 0 is impossible. Agrees with
  `cgpt/.../gb/rank.py`.
- `elim.py` (python-flint 0.9, 0.1 s): the scale eliminated by resultants of the 6x6 minors E_j; gcd of the
  resultants = const·k^12·R with R of degree 66, identical to the R of `check.py`; R mod p factored for ten primes
  near 10^6 (irreducible modulo 1000037).
- `irred.py` (python-flint, under 1 s): Rabin's irreducibility test of R modulo 1000037, with a negative control
  (R modulo 1000039). Proves R irreducible over Q without a factoring routine.
- `place.py` (python-flint, 1 s): at l = 1000039: 794614 is the only root of R in F_l and is simple; the E_j at
  that point have gcd c - 228351; ranks of U, U_7 and the pairing; tests A, B, P fail; positive controls of the
  three test implementations.

## How to run

The exact steps need python-flint (0.9 was used; on the workstation it is in an existing virtual environment) and
SymPy (1.14). Each script runs in seconds and under 100 MB.

    cd code
    python3 -B sp_derive.py                 > ../logs/sp_derive.txt      # SymPy only
    python3 -B elim.py R66.txt              > ../logs/elim.txt           # writes R66.txt
    python3 -B irred.py R66.txt             > ../logs/irred.txt
    python3 -B place.py R66.txt             > ../logs/place.txt
    (cd ../../../../cgpt/order14-24/bb/gb && python3 -B check.py) > ../logs/rerun_check.txt

`logs/R66.txt` is the R written by `elim.py` (constant term first). To compare with `check.py`, a scratch copy of
`check.py` that writes its R was used (not kept; one added line `open(...).write(...)` after `R,=...`); the two
coefficient lists are equal.

## Conventions in the own code

Polynomials in t are coefficient lists indexed by the power of t (index 0 = constant term), unlike `check.py`
(index i = power i+1). The 6x6 minors are expanded along the K row; E_0 omits the t^1 column (in `check.py`,
E_0 omits t^7), so the multiplicity of the factor k differs (12 here, 22 there). Test B uses coordinates in an
rref basis of U_7 and explicit roots in F_{l^2}; test P uses explicit roots of K/t in F_{l^2}; `check.py` uses
gcds with the defining polynomials instead.

## Open

Nothing in the certificate. The quoted inputs (CHECK.md, Section 3) were not rechecked here.
