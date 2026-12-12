# Notes: check A of the 147-stage order-36 method (cgpt/order36-gap)

Result (details, labels and reproduction in `CHECK.md`): the claim holds. There is a 147-stage explicit RK method
with real algebraic coefficients of classical order exactly 36 [P, I]; `run.sh` reproduces the tableau byte for byte
on the workstation without changes [I]; bush defect interval confirmed [I]; own exact counts and rounding test [X];
own numerical tests of the stored adjoint against Theorem E's hypotheses and of the final tableau on 1,505 trees [N].

Corrections: none of substance. Remarks: the brackets of the seven roots are recomputed, not recorded, in the replay;
the header certifies 1e-65, the log 3.7e-100; nodes outside [0, 1] are allowed by Lemma A / Theorem E.

Open: nothing for this claim beyond what the previous checks left open (line-by-line algebra of `parts.join`).
