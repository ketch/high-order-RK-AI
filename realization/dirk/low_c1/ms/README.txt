msolve inputs (all rooted trees, expanded) and outputs for the [M] statements in ../NOTES.md.
How the stored .ms files were made (corrected 2026-12-12 after check A, correction A-4): on 2026-12-11 make_ms.py
wrote the characteristic line "0", and the 65521 on line 2 and the extra equations of the four p5s4_inv11_* variants
(u*b1-1, v*a44-1, v*a41+v*a42+v*a43+v*a44-v-1, c_2 c_3 expanded) were put in by hand. make_ms.py now takes the
characteristic (option P=<int>, default 65521; P=0 is refused) and the options invb1, inva44, invc4m1, c2c3zero, and
reproduces all eight stored .ms files byte for byte (checked 2026-12-12 with cmp):
  python3 make_ms.py 4 3 p4s3_inv11.ms inv11
  python3 make_ms.py 5 4 p5s4_inv11.ms inv11
  python3 make_ms.py 5 4 p5s4_inv11_X.ms inv11 X      (X = invb1, inva44, invc4m1, c2c3zero)
  python3 make_ms.py 6 5 p6s5_inv11.ms inv11
  python3 make_ms.py 6 5 p6s5_a11zero.ms a11=0
The runs modulo 32003 and 1073741789 used the same files with line 2 replaced (same as P=32003, P=1073741789):
  sed "2s/.*/P/" X.ms > X_pP.ms; msolve -g 2 -t 1 -f X_pP.ms -o X_pP.gb
Do not run msolve -g 2 on a file with characteristic 0: msolve then works modulo one random prime of its own.
The .gb files are the outputs ([1] = Groebner basis {1}, no solution over the algebraic closure of F_P).
p6s5_a11zero.ms (control with a_11 = 0, methods exist) did not finish within 55 s on the laptop (2.6 GB); the
controls that finished are p4s3_inv11 and p5s4_inv11 (bases different from {1}).
The .sing files are Singular scripts over Q (ms2sing.py); std over Q did not finish within 60 s for the p = 5 systems.
The exact results over Q are in check A (../../../checks/dirk_low_c1_a/sing/, outputs in its logs/workstation/):
Singular std / slimgb with more time and, at p = 6, a case split a_55 = 0 / a_55 != 0.
