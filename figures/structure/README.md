# The structure of high-order Runge–Kutta methods in five figures

These figures show patterns in the methods with the fewest stages known to us. They use the methods in the main [README](../../README.md) as of **2026-12-08**.

> **This page is not kept up to date.** New methods found after 2026-12-08 are not included, so numbers here can be older than those in the main README. The figures and the text should be updated once, when the project is finished.

Nothing here is peer reviewed. Each section says what is proved and what is only observed in these methods. Many of the methods are numerical: their order conditions hold to many digits, but the existence of an exact method is not proved.

## Notation

A method of order $p$ with $s$ stages has coefficients $A$ ($s\times s$), $b$ and $c$. Let $C=\mathrm{diag}(c)$, and let $\mathbf 1$ be the vector of ones. The *node* of stage $i$ is $c_i$. In explicit methods $A$ is strictly lower triangular; in diagonally implicit (DIRK) methods it is lower triangular.

**Defects of the stages.** For linear problems $y'=M(t)y$, the order conditions involve only vectors such as $AC\mathbf 1$ or $CA\mathbf 1$: products ("words") of $A$ and $C$ applied to $\mathbf 1$. Each such vector approximates a polynomial in $c$. For example, $AC\mathbf 1$ approximates $c^2/2$ (powers of $c$ are taken componentwise). The difference, here $AC\mathbf 1-c^2/2$, is called a *defect*. It measures an error of the individual stages.

**The spaces $F_k$.** $F_k$ is the space spanned by the defects of all words with at most $k$ letters. A method of order $p$ must hide these errors from the result: $b$ is orthogonal to $F_{p-1}$. The larger the space $F_k$, the more stages are needed.

**The spaces $\hat F_k$.** These are defined in the same way for row vectors, starting from $b$ and multiplying by $A$ and $C$ from the right.

The lower bounds on the number of stages come from lower bounds on the dimensions of these two families of spaces; see [`short_proofs.tex`](../../writeup/proof/short_proofs.tex).

**Two-part methods.** Our explicit methods of order 18 and higher consist of two parts. The first part computes an approximation of the solution on the whole step, as a polynomial in time (*dense output*), but of an order much lower than $p$. The second part improves the result at the end of the step by a linearized correction. The correction is an idea of M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)); the version used here is Theorem E in [these notes](../../realization/nonlinear/build/NOTES.md).

## 1. Single stages have low order, combinations have high order

![Order of every stage alone and of its best combination with earlier stages](final/f04_orders.svg)

**What is shown.** Each stage approximates the solution at time $c_ih$, where $h$ is the step size.
- Orange squares: the order of this approximation.
- Blue circles: the highest order that can be reached by a linear combination of this stage (with a nonzero coefficient) and earlier stages, in which the errors cancel. More precisely, it is the largest $j$ for which such a combination is orthogonal to $F_j$.

**What to see.** The single stages stay at a low order for a long time. In the 60-stage method of order 23, most of the first stages have order 4, and all stages from number 27 on have order 11. The combinations improve steadily and reach order 22 at the last stage. That is what the method needs: order $p$ means that the combination with the weights $b$ is orthogonal to $F_{p-1}$.

So these methods do not reach their order with accurate stages. They arrange the errors of inaccurate stages so that they cancel in the end.

**Why the circles jump down.** At stage 21 of the order-23 method, the combinations fall back from order 12 to order 8. The first 19 stages are a complete method of order 12, and stage 20 is its result. After that, new stages are added to obtain the dense output.

**Status.** The last circle at $p-1$ is the order condition. The level of the squares in the later stages follows from the construction for orders 18 and higher, and is observed at lower orders.

## 2. Where the stages above the lower bound are

![Number of stages above the lower bound, split into columns, rows and the rest](final/f06_excess.svg)

**What is shown.** The height of a bar is the number of stages of the best known method minus the proven lower bound. To split it, put $k=\lfloor p/2\rfloor$. The stages can be counted as

$$s=(k+1)+\dim F_k+\dim\hat F_{p-1-k}+\varepsilon+r ,$$

where $\varepsilon$ is 1 for odd $p$ and 0 for even $p$, and $r\ge0$ is the number of stages that this count does not explain. The lower bound is this sum with $r=0$ and both dimensions at their proven minimum. Therefore the excess has three parts:
- Blue: $\dim F_k$ above its minimum.
- Orange: $\dim\hat F_{p-1-k}$ above its minimum.
- Gray: $r$.

**What to see.**
- For explicit methods there is no excess up to order 13, so these methods have the fewest stages possible.
- At orders 14 to 16 the excess is only in the columns. From order 17 on it is in both columns and rows, but in general not in equal parts: the split is 7 to 1 at order 20, and 20 to 19 at order 31.
- The lower panel shows DIRK methods of order $p+2$ below explicit methods of order $p$. The excess is the same for $p=12$ to 17. For $p=18$ and 19 the DIRK methods have two fewer excess stages.

**Status.** The lower bounds and the formula are proved. The split belongs to these particular methods; other methods with the same number of stages could have another one. The agreement between explicit and DIRK methods is an observation about the best methods known now.

## 3. Equal nodes near both ends

![Stages with equal nodes, counted from the start and from the end](final/f08_equal_nodes.svg)

**What is shown.** Each row is one explicit method. Joined stages have the same node $c_i$. The left half counts the stages from the start, and the right half from the end, so 4′ and 5′ are the fourth and the fifth stage from the end.

**What to see.**
- Stages 4 and 5 counted from the end have equal nodes in every method shown.
- Stages 4 and 5 counted from the start have equal nodes in all methods except those of orders 9, 10, 19, 20 and 21.
- Many other pairs repeat from one method to the next. Some of them are there because the long methods contain shorter ones: the last pair of the 19-stage method of order 12, stages 15 and 16, appears again in the method of order 23.

**Why.** $\dim F_4$ is at least 3. The lemma "Opening" in [`short_proofs.tex`](../../writeup/proof/short_proofs.tex) shows for $p\ge8$ that if $\dim F_j$ has its smallest value $j-1$ for $j\le4$, then $c_4=c_5$. The first stages then begin like the classical four-stage methods of order 4. The five exceptions have $\dim F_4=4$.

**Status.** At the start, equality is proved under the condition of the lemma. (At order 18 the condition fails, with $\dim F_4=4$, but the two nodes are equal anyway.) At the end it is observed. The same lemma would apply to the reflected method if $bA=b(I-C)$, but we did not test this condition for all methods shown.

## 4. The second part uses few combinations of the first

![Rank of the blocks of the coefficient matrix](final/f09_narrow.svg)

**What is shown.** After $m$ stages have been computed, the later stages and the result use them only through certain linear combinations. The number of independent combinations is the rank of the block with rows $>m$ and columns $\le m$ of the matrix $A$ with $b$ added as the last row. The upper panel shows this rank for the 60-stage method of order 23. The gray line is the largest rank that the size of the block allows.

**What to see.** The rank has a minimum between the two parts of the method. After 26 stages, only 7 combinations of these 26 stages are used by the remaining 34 stages and the result. Four more stages complete the first part, and the rank is then 11. This is the degree of the dense output: the second part uses the first part only through the dense output, a polynomial of degree 11 with a known value at the start of the step.

The lower panel shows the same for the explicit methods of orders 18 to 31. The dark bars are the rank at the narrow place (6 to 9), and the total height is the degree of the dense output (8 to 15). Both grow slowly with the order.

**Status.** The construction suggests these numbers. They were computed for all 14 methods, not proved. Methods of lower order and DIRK methods also have narrow places, which we have not explained.

## 5. Nonlinear problems add no new errors in these methods

![Dimension of the space of defects of all trees](final/f10_trees.svg)

**What is shown.** For nonlinear problems there is one order condition for every rooted tree, far more than for linear problems. The additional conditions involve componentwise products of vectors, such as $(Ac)\cdot(Ac)$. Their defects are defined as before. The figure shows the dimension of the space spanned by the defects of all products of trees with at most $k$ vertices.
- Left: the method of order 23 with 60 stages. The black line is the number of such defects, which grows very fast. The blue line is the dimension of the space that they span. The dashed line is the proven minimum.
- Right: two methods with 19 stages. One has order 12 for all problems (blue). The other was made for linear problems only, where it has order 12 (orange).

**What to see.** In the methods that have their full order for nonlinear problems, all trees together span no more dimensions than the words for linear problems alone. In the method made for linear problems only, they span more.

This may be related to the fact that at orders 12 and 13, methods for all problems need no more stages than methods for linear problems, although they satisfy many more conditions.

**Status.** This is an observation, not a theorem. It holds for all methods shown on this page, as far as their stored digits allow a test, and for all 116 files of methods of full order that we could test. (87 other files were skipped, nearly all because they have too few digits, and 25 large files were not tested.) Of ten files of methods made for linear problems only, nine have larger spaces for trees; the tenth was tested only for part of the values of $k$. For large $k$ the equality is sometimes forced, because the order conditions limit the dimension. We have no proof and no counterexample.

## How the data were checked

The dimensions, orders, nodes and ranks were computed by one program and compared with a second one, written by another AI agent with different algorithms. There was no disagreement for the 35 methods used. For the largest methods, the stored digits are not enough to decide the dimensions at large $k$; everything drawn in Sections 1 and 2 was checked.

Details, sources of the methods, open questions and commands for redrawing the figures are in [`final/NOTES.md`](final/NOTES.md). The programs stop with an error if the main README lists a method with fewer stages than the one drawn, so an update begins with the list of files in `final/common.py`.
