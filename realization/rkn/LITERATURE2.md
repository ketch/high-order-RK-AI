# Literature on explicit RKN stage counts, second batch (2026-12-11)

One research agent; not checked. Continues `LITERATURE.md` (Sommeijer 1993). The table of known (order, stages) pairs
is in `NOTES.md` Section 1. Labels: [Q] stated in the source at the location given; [R] bibliographic record or abstract
only (the paper itself was not opened); [H] my reading.

## Opened

- **Hairer, Norsett, Wanner, *Solving ODEs I*, 2nd ed., Section II.14** (`literature/hairer vol1.pdf`).
  - (14.8): explicit Nystrom methods for y'' = f(x, y); Definition 14.1 (order p: both y and y' errors O(h^{p+1})).
  - Definition 14.11 (SN-trees) and Theorem 14.12 (order conditions with 1/((rho+1)gamma) for bbar, rho <= p-1, and 1/gamma
    for b, rho <= p); Table 14.3 lists the 13 SN-trees of order <= 5 [Q]. Reproduced exactly by `rkn_trees.py` [X].
  - Table 14.2: Nystrom's order-4 method with 3 stages and order-5 method with 4 stages [Q]; text p. 285: the order-5
    method needs four evaluations, against six for RK methods [Q].
  - Lemmas 14.13, 14.14 and (14.26)-(14.29): simplifying assumptions bbar = b(1-c), abar 1 = c^2/2 and their
    generalizations; p. 293 sketches the construction of order 5 with 4 stages [Q].
  - p. 290: with abar_ij and a_ij both free (y'' = f(x, y, y')), the RK conditions are a subset of the Nystrom
    conditions, so the extra freedom cannot raise the order [Q]; Exercise 3 [Q].
  - p. 294: embedded pairs: Fehlberg (1972); Bettis (1973) 5(4); Dormand-Prince (1978) 7(6); Filippi-Graf (1986) 8(7),
    9(8), 10(9), 11(10); Dormand-El-Mikkawy-Prince (1987) 8(6) and 12(10) [Q]. No stage counts are given there.
  - Exercise 5 (p. 301): extrapolation gives order p = 2k with p^2/8 + p/4 + 1 stages [Q].
  - No lower bound on stage counts in Section II.14 [H, read pp. 283-301].

## Records or abstracts only

- E. Hairer, *Methodes de Nystrom pour l'equation differentielle y'' = f(x, y)*, Numer. Math. 27 (1977) 283-300,
  doi:10.1007/BF01396178 [R, University of Geneva archive, unige:12535]: methods of all orders for s = 2, 3, 4,
  one-parameter methods for s = 5, 6, and special methods of order s-1 for s = 8, 9, where s-1 is the number of
  evaluations per step (summary of the abstract). So order 7 with 7 and order 8 with 8 evaluations [R].
- E. Hairer, G. Wanner, *A theory for Nystrom methods*, Numer. Math. 25 (1976) 383-400, doi:10.1007/BF01396335 [R,
  unige:12534]: theory of Nystrom trees; notes errors in earlier tables of conditions up to order 7.
- E. Hairer, *A one-step method of order 10 for y'' = f(x, y)*, IMA J. Numer. Anal. 2 (1982) 83-94,
  doi:10.1093/imanum/2.1.83 [R, publisher page]: 440 nonlinear equations solved; the abstract gives no stage count
  (Sommeijer gives 11, `LITERATURE.md`).
- J. R. Dormand, M. E. A. El-Mikkawy, P. J. Prince, *High-order embedded Runge-Kutta-Nystrom formulae*, IMA J. Numer.
  Anal. 7 (1987) 423-430, doi:10.1093/imanum/7.4.423 [R]: pairs 8(6) and 12(10). (Corrected after the checks of 2026-12-11: checker B gives
  doi:10.1093/imanum/7.2.235 for a 1987 paper of these authors; which DOI belongs to which paper is unconfirmed. Their
  FSAL 6(4) pair and that of Papakostas-Tsitouras 1999 use 5 evaluations per step but are 6-stage methods.) A MATLAB File Exchange page
  implementing the 12(10) pair (RKN1210) states 17 function evaluations per step [secondary, not checked in the paper].
- E. Fehlberg, NASA TR R-381 (1972), NTRS record 19720012011 [R]: classical eighth- and lower-order RKN formulas with
  stepsize control for y'' = f(t, y); formula tables not read.
- S. Filippi, J. Graf, J. Comput. Appl. Math. 14 (1986) 361-370 [R, HNW bibliography].

## Searches without result

Web and alphaXiv searches (2026-12-11) for lower bounds / order barriers / minimal stage numbers of explicit RKN methods
for y'' = f(t, y): nothing beyond Sommeijer's unproved "order <= 2s" (`LITERATURE.md`). One result concerns RKN
*splitting* methods (minimum 17 stages at order 8 for that class, arXiv 2202.01541, not opened), a different class.
