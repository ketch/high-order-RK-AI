# Ordinary tableaux: a short proof with at most k more stages

Date: 2026-12-07. Proof by the supervisor. Status: checked independently in `../../checks/quadratic_construct/CHECK_ORDINARY.md` (correct; its clarifications are included). Not formalized. Notation of `NOTES.md` (pipeline: Theorem 1; joining: Theorem 2) and of `../lower/NOTES.md` (Lemma 1: adding a stage).

**Statement.** *For every k >= 1 there is a system (A,C,z), admissible at k, with distinct nodes, all z_s != 0, at most N1(k) + k stages, and such that no unit column e_s lies in F_k. Hence S(p) <= (2/3)p^{3/2} + O(p) for ordinary explicit Runge-Kutta methods (c = A1).*
(The independent checker has a longer proof without the k extra stages: `../../checks/quadratic_construct/CHECK.md`.)

Let Lam_j be the space of all rows of order j of the present system (with any functional). A *null row* of order j is a row in Lam_j with functional 0. "The front" means the number f_n of Theorem 1; all functionals on P_{f_n} are available after layer n.

**Free stages.** Suppose all functionals on P_{j-1} are available (the front is at j-1 or later), j >= 1. Choose a new node x, *any* m' in Lam_{j-1} and any number beta. There is a functional nu on P_j with nu((t-x)f) = -m'(f) for f in P_{j-1} (m'(f): the functional of m') and nu(1) = beta, since P_j = (t-x)P_{j-1} + K. Let g be a row of order j-1 for nu(J.). Lemma 1 gives a stage s and a row r = delta_s - m'(C-x)^{-1} of order j. Here z_s = beta + m'(C-x)^{-1}z, and **z_s != 0 for all beta except one.** The entries of r at the old stages v are -m'_v/(c_v - x), so r is nonzero exactly where m' is, and at s.

**The modified pipeline.** Run the pipeline of Theorem 1. Each time the front reaches a new value f = 1,...,k (after the layer that moves it), add one free stage of order j = f, with a generic m' in Lam_{f-1}. This costs k stages. Nothing in the proof of Theorem 1 is affected by additional stages with new nodes. Two properties hold after the free stage for the front f.

(N) *There is a null row eps of order f whose entry at the free stage is not zero.* The front was at f before the free stage was added, so an older row has the same functional as r, with order f. Take the difference.

(U) *For every stage v there is a row of order f that is nonzero at v.* Induction on f. For f = 0 only stage 1 exists; take delta_1. Let (U) hold for f-1 after its free stage. The stages added later, before the free stage for f, are those of the layers n' that start when the front is at f-1. The last row r_{n',n'} of such a layer has order n' >= f, and it is nonzero at all stages of the layer: r_i = delta_i + r_{i-1}(C-x_i)^{-1}, because inside a layer Lemma 1 is used with exactly m' = -r_{i-1}. So for every old stage v there is a row in Lam_{f-1} that is nonzero at v (the orders may be higher), and a generic m' in Lam_{f-1} is nonzero at all old stages. Then r has order f and is nonzero at all stages.

**All z_s != 0 in the pipeline.** Consider layer n with f = f_{n-1}, nodes x_u, and the row rho of order f for psi_n * product(t - x_v) used at its first stage. rho may be replaced by rho + theta*eps with the null row eps of (N). As in CHECK.md, (2): z_u * product_{v<u}(x_u - x_v) = psi_n(s_u) - (rho + theta*eps)(C - x_u)^{-1}z, s_u = product_{v != u}(t - x_v).
The function x -> eps(C-x)^{-1}z = sum_v eps_v z_v/(c_v - x) is not zero, since the nodes are distinct, the old z_v are not zero and eps != 0. It depends on older stages only. So choose first the nodes x_u, outside a finite set, such that its values at the x_u are not zero; then rho, which depends on the nodes; then theta. All but finitely many theta give z_u != 0 for all u. For f = 0 there is only layer 1 with one stage, and z = psi_1(t)/x_1 != 0, since psi_1(t) is a nonzero multiple of nu(t^h).

**No unit column in F_k.** Every row of order k vanishes on F_k. If e_v were in F_k, every row of order k would have the entry 0 at v, which contradicts (U) for f = k. (Only the second system in a join needs this.)

**Joining.** In Theorem 2, scale the first system by h1 and the second by h2. The checker's computation, which I verified: as h1 -> 0, z_s tends to X^{-e-1} y_s(t^{e+1}), where X != 0 is the node of stage s of the second part, and y_s(t^{e+1}) is a sum of nonzero multiples of h2^{-d}(B_d)_s, with the rows B_d for the coefficients of t^d in the second system. If e_s is not in F_{e'}, the rows B_d can be chosen, by adding null rows, such that not all (B_d)_s vanish.
So for generic h1, h2 all z_s != 0, and the joined method is an ordinary tableau after rescaling. Its number of stages is at most N1(e) + e + N1(e') + e', and with e, e' = p/2 + O(1) this is (2/3)p^{3/2} + O(p). QED
