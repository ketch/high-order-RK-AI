# Existence proofs for order 16 with 31 stages and order 21 with 52 stages

Written by ChatGPT (2026-12-08). These are the first two sections of its note in `cgpt/priority-work/`, copied without changes except for the links. The programs are in that folder.
Checked in [CHECK.md](CHECK.md), where one gap in the argument of `join21.py` is closed (Section 5, "Repair"). Not peer reviewed.

## Order 16 with 31 stages

Use the 14-stage left half of [the order-15 certificate, Sections 2–3](../../checks/order15_28/CHECK.md) and the 17-stage reflected right half of [the order-16 construction, Section 7](../../one_more/order16/NOTES.md). Fix the free ratio on the left to 1/3. With the notation there, the four-dimensional left kernel is represented by a basis L. The joining conditions are the eight pairings of its elements with J²ω and (s−X)Jω and the determinant of the four pairings against ω, sω, s²ω, Jω. Rescale the right variable before pairing. Together with the equation selecting the case-2 opening these give a square system of ten equations. Its Krawczyk image lies strictly inside a box of radius 1e−80, with contraction below 1.6e−50. The three-by-three minor and the positive quadratic discriminant used to recover the four order-eight rows are checked by interval division and square root.

For the hidden parameters use the eight original product equations. This avoids requiring a converse for the later seven-equation reduction. Their Krawczyk image has radius at most 1.07e−72 inside a box of radius 1e−70, uniformly over the enclosed visible parameters. All stage normalizations, the disjointness of the two sets of nodes across the join, and the rank tests pass. The zero is isolated in an algebraic system over the rationals, so its coordinates are real algebraic.

Here is how the rank and support checks enter the order proof. The grade-six rows on the left separate all polynomials through degree six, and the grade-seven rows on the right do so through degree seven. For the only remaining cut, left seven against right eight, the four recovered right functionals pair with a basis of L. Thus the kernel orthogonality in the word-join lemma holds through total length 15. The right grade-seven word columns span all 17 coordinates, by their eight polynomial directions and the nine independent defect columns checked in rank16.py. The corresponding left span at grade seven is all 14 coordinates, by ten independent defect columns and at least four polynomial directions.

In the notation of Sections 5–6 of the order-15 certificate, every defect through degree eight lifts from its left part v to a graph with right entries −ρᵢv/ηᵢ. This follows by pairing with each of the 17 right coordinate rows of length at most seven. The rows ρᵢ vanish on Z = {2,…,8,11}, as do the left weights there, by the moment argument of that certificate. The left rank and the row of stage 11 identify the grade-six defects as its kernel on the eight coordinates Z. Mixing stages 4 and 5 puts (Ae₂)² in that kernel. In degree seven there are exactly two further directions, t₁ and t₂, from the two evaluation columns on the live stages. In degree eight every live restriction lies in the graph on the five left coordinates other than Z and the first stage. The checked five-vector basis consists of the left parts of t₁, t₂, Ct₁, Ct₂ and the last left unit vector. The lifts of Ct₁ and Ct₂ equal C times the corresponding lifted vectors since ρᵢ(C−yᵢ)t vanishes by the word conditions. Hence the eight equations in trees16.py kill both products against every degree-eight defect. Symmetry identifies the duplicated mixed entry in each of the two three-entry Gram matrices.

Finally b(A−1+C) vanishes on the right by consistency of the reflected half and annihilates the joined word columns through length seven by integration by parts. Their left restrictions span, so bA=b(1−C). Together with the inherited grade-two and grade-three defect spaces this gives precisely the hypotheses of the [two-defect all-trees lemma, Section 5](../../one_more/order16_31/NOTES.md). The next bush has defect approximately −4.25e−7 with interval radius below 6e−50. Reconstructing the full tableau and comparing every coefficient, including omitted zero entries, bounds the largest error in the project's stored decimals by 2.81e−49 scaled by max(1, absolute stored value).

[Visible equations](../../../cgpt/priority-work/join16.py) · [Hidden equations](../../../cgpt/priority-work/trees16.py) · [Rank and support log](../../../cgpt/priority-work/rank16.log) · [Coefficient comparison](../../../cgpt/priority-work/tableau16.log)

## Opening 5 and order 21 with 52 stages

Isolate the unique real root of 216k⁵−738k⁴+723k³+72k²−346k+48 in (0.149,0.150). In the quintic field adjoin the positive square root in the two-node construction. The discriminant is strictly positive by rational interval evaluation. Choose the repeated nodes in the order w,p,p,w. Exact elimination on paired stage and polynomial columns verifies every indicated opening row on every word of length at most nine, including the additional degree-nine row formed from stages 13–15. At each length retain an exact basis before applying A and C again. The common polynomial kernels in degrees seven, eight and nine have dimensions 2, 5 and 8.

Fix the three normalized predictor marks by rounding the ratios of the stored solution to 24 decimal places. Fix the first chain node to its stored scaled value. The seven remaining unknowns are the scale d, the first mark a, and the other five chain nodes. Their rational equations are in chain21.py. The four conditions f₀Jc=f₁Jc=f₁J²c=f₂J²c=0 determine the four coefficients of the last kernel element c after fixing its coefficient of b to one. The condition f₁J³(b−b₁u)=0 gives b₁. Eliminate X,k₁,k₃,k₄ by the indicated linear equations, and eliminate the last free coefficient ζ using the third kernel vector. This leaves the two node conditions and five evaluations of corrected integration functionals on the last two kernel vectors. The interval inclusion in radius 1e−95 has contraction below 2.7e−64. The determinant of f₁,…,f₄ on the four remaining kernel vectors is nonzero.

For clarity, the following verifies why the reduced equations suffice for the stage reconstruction. Use physical coordinate q, integration J, and the polynomial names of chain21.py. Put N=Ju, D=b−b₁u, E=JD, T=(q−y₁)u, B=α+βb₁ and H=2b₁+L₂. The two node equations and the opening identity for qb−2Jb give

    c = D + θT + BN + βE,      qD = 2E + HN − θy₂T,      H + By₁ = 0.

The kernel in degree eight after stage 16 has basis T,N,E,c. Write U for the span of Jc, (q−X)c, JE−k₁c, JN−k₃E−k₄c. These belong to the opening kernel in degree nine, as follows from its checked description by the degree-eight polynomials and their images under J and q. Modulo U we have

    Jc = 0,   qc = Xc,   JE = k₁c,   JN = k₃E+k₄c,
    θ JT = −E−B JN−β JE,
    qN = JT+JN+y₁N,      qE = 3JE+H JN−θy₂ JT.

The last two identities follow by integrating q times a polynomial. Multiplication is triangular on the successive quotients that remove T,N,E,c, with diagonal y₂,y₁,y₄,X. For example qT−y₂T belongs to the span of c,E modulo U because H+By₁=0. Integration maps each remaining space into the next one. Thus the four stage functionals provided in join21.py have integration and multiplication predecessors and leave exactly U in degree nine. The four rows cut the opening's eight-dimensional degree-nine kernel independently by their successive unit values.

The second occurrence of y₁ requires a zero coefficient at stage 16. Write l for the functional at stage 17, normalized by l(T)=1, and h for that at stage 18. In the multiplication predecessor of h the coefficient of row 17 is (y₂−y₁)h(T), by evaluation on T. The coefficient of row 16 is then h(T)−(y₂−y₁)h(T)l(u), by evaluation on u. Row 17 itself has stage-16 entry l((q−y₂)u)/(y₁−y₂) in the normalization where row 16 has entry one. Substitution gives zero exactly. A common scaling of coordinates and functionals leaves the cancellation intact.

For chain step j the multiplication predecessor is fⱼ₋₁. The seven equations and eliminations above ensure that fⱼJ can be corrected by earlier chain rows to kill U for j=1,…,4. For j=5,6 this holds by the checked invertible four-by-four minor. This justifies solving predecessor equations by an independent minor. An overdetermined residual interval containing zero is only a cross-check. The remaining divisions check distinct nodes wherever required. The terminal row has full support, all reflected nodes avoid the physical marks, and the degree-nine rows separate all degree-nine polynomials.

The exact 26-stage predictor checks 1,205 trees through order ten for dense output and at the marked stages. Apply [Theorem E](../../nonlinear/build/NOTES.md) with dense order n=10, e=9, five reused marks and a six-stage chain. The 26 predictor stages and 15+5+6 reflected stages give order 21 with 52 stages. The order-22 bush defect lies near 2.06e−8, with radius below 2e−98. The independent three-system series test on the exported decimals gives relative defects through order 21 below 2e−63 and order-22 defects of 1.8, 1.7 and 33.

[Opening check](../../../cgpt/priority-work/opening5.log) · [Reduced system](../../../cgpt/priority-work/chain21.py) · [Reconstruction log](../../../cgpt/priority-work/join21.log) · [Tableau](../../../search/solutions/s52_p21_cgpt.txt) · [Independent series tests](../../../cgpt/priority-work/series21.log)

## Reproduction

From the root of the repository, with Python 3, SymPy, mpmath and FLINT installed:

    p=cgpt/priority-work
    python3 -B "$p/rank16.py"
    python3 -B "$p/tableau16.py"
    python3 -B "$p/opening5.py"
    cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o field.so
    RK21_FIELD=./field.so python3 -B "$p/join21.py"
