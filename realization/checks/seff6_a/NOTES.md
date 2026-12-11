# Checker A of effective_order/seff6 (2026-12-11)

Verdict and details: `CHECK.md` (holds with corrections; the corrections are minor and do not affect the results).

- `indep.py`: independent implementation (trees, product by recursive trunk expansion, group inverse, RK
  characters, H extension, effective-order residuals in two forms, forward-mode Jacobian, Krawczyk test in
  python-flint balls). `python3 indep.py controls` runs the exact controls; `python indep.py box FILE.json
  --krawczyk --neg` checks one certified box (needs python-flint).
- `logs/controls.log` [X], `logs/box_*.log` [I].
- No new methods (the certified methods are the author's).
- Open: nothing for the claims checked; the 11-stage linear method of effective order 9 is not claimed by the author.
