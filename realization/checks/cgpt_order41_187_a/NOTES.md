# Notes: check A of the 187-stage order-41 claim (cgpt/order41)

Results, labels, method and reproduction are in `CHECK.md`. Summary:
- Verdict: holds. A strictly explicit 187-stage tableau with real algebraic coefficients and classical order exactly 41
  exists; the printed decimals are within 2e-190 max(1,|v|) of it [P, I, with quoted lemmas and the seed certificate].
- `run.sh` reproduced byte for byte; log identical to `verify.log` except resource lines (laptop, 27 s, 149 MB).
- Own replay `code/mirror41.py`: opening, rational preparations and first pencil exact [X]; the rest in mpmath [N];
  all counts, ranks and pencil roots agree with the README and the log.
- No new method was found (this is a check), so there is no `methods/` folder.

Open: an own tree-by-tree test of the decimals and the workstation copy of the run (workstation unreachable during
this check); an exact replay of the seven square predictor preparations (needs the workstation; entries grow fast).
