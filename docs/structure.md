---
layout: default
title: The structure of the methods
description: Patterns in the explicit and DIRK Runge–Kutta methods with the fewest stages known, in five figures.
---

These figures show patterns in the methods with the fewest stages known. They use the methods in the table on the page [Bounds]({{ '/bounds/' | relative_url }}) as of **2026-12-16**: explicit methods of orders 4 to 33 and DIRK methods of orders 14 to 22. The explicit methods of orders 34 to 41 are not drawn yet; those of orders 35 to 41 are built in a different way.

The results on this page are not peer reviewed. Each section says what is proved and what is only observed in these methods. Some of the methods are numerical: their order conditions hold to many digits, but the existence of an exact method near them is not proved. These are the DIRK methods of orders 18 to 22 and the explicit methods of orders 21 and 22 drawn here; at orders 21 and 22 exact methods with as many stages are known, but they are other tableaux, not used here.

## Notation

A method of order $$p$$ with $$s$$ stages has coefficients $$A$$ ($$s\times s$$), $$b$$ and $$c$$. Let $$C=\mathrm{diag}(c)$$, and let $$\mathbf 1$$ be the vector of ones. The *node* of stage $$i$$ is $$c_i$$. In explicit methods $$A$$ is strictly lower triangular; in diagonally implicit (DIRK) methods it is lower triangular.

**Defects of the stages.** For linear problems $$y'=M(t)y$$, the order conditions involve only vectors such as $$AC\mathbf 1$$ or $$CA\mathbf 1$$: products ("words") of $$A$$ and $$C$$ applied to $$\mathbf 1$$. Each such vector approximates a polynomial in $$c$$. For example, $$AC\mathbf 1$$ approximates $$c^2/2$$ (powers of $$c$$ are taken componentwise). The difference, here $$AC\mathbf 1-c^2/2$$, is called a *defect*. It measures an error of the individual stages.

**The spaces $$F_k$$.** $$F_k$$ is the space spanned by the defects of all words with at most $$k$$ letters. A method of order $$p$$ must hide these errors from the result: $$b$$ is orthogonal to $$F_{p-1}$$. The larger the space $$F_k$$, the more stages are needed.

**The spaces $$\hat F_k$$.** These are defined in the same way for row vectors, starting from $$b$$ and multiplying by $$A$$ and $$C$$ from the right.

The lower bounds on the number of stages come from lower bounds on the dimensions of these two families of spaces; see the page [Lower bounds]({{ '/lower-bounds/' | relative_url }}).

**Two-part methods.** The explicit methods of orders 20 to 33 shown here consist of two parts. The first part computes an approximation of the solution on the whole step, as a polynomial in time (*dense output*), but of an order much lower than $$p$$. The second part improves the result at the end of the step by a linearized correction. The correction is an idea of M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326)); the version used here is Theorem E in [these notes]({{ site.blob }}realization/nonlinear/build/NOTES.md). The methods of orders 18 and 19 are built differently, from both ends, like the DIRK methods shown here: a block of stages at the start, a few middle stages, and a block at the end that is built like the start of the reflected method.

## 1. Single stages have low order, combinations have high order

![Order of every stage alone and of its best combination with earlier stages]({{ '/assets/structure/f04_orders.svg' | relative_url }})

**What is shown.** Each stage approximates the solution at time $$c_ih$$, where $$h$$ is the step size.
- Orange squares: the order of this approximation.
- Blue circles: the highest order that can be reached by a linear combination of this stage (with a nonzero coefficient) and earlier stages, in which the errors cancel. More precisely, it is the largest $$j$$ for which such a combination is orthogonal to $$F_j$$.

**What to see.** The single stages stay at a low order for a long time. In the 60-stage method of order 23, most of the first stages have order 4, and all stages from number 27 on have order 11. The combinations improve steadily and reach order 22 at the last stage. That is what the method needs: order $$p$$ means that the combination with the weights $$b$$ is orthogonal to $$F_{p-1}$$.

So these methods do not reach their order with accurate stages. They arrange the errors of inaccurate stages so that they cancel in the end.

**Why the circles jump down.** At stage 21 of the order-23 method, the combinations fall back from order 12 to order 8. The first 19 stages are a complete method of order 12, and stage 20 is its result. After that, new stages are added to obtain the dense output.

**Status.** The last circle at $$p-1$$ is the order condition. The level of the squares in the later stages follows from the construction for the two-part methods (orders 20 to 33), and is observed at lower orders. In the methods of orders 18 and 19, which are built from both ends, all stages from stage 15 or 17 on have order 8.

## 2. Where the stages above the lower bound are

![Number of stages above the bound of the middle cut, split into columns, rows and the rest, with the best lower bound known]({{ '/assets/structure/f06_excess.svg' | relative_url }})

**What is shown.** Put $$k=\lfloor p/2\rfloor$$. For the methods shown, the stage count splits as

$$s=(k+1)+\dim F_k+\dim\hat F_{p-1-k}+\varepsilon+r ,$$

where $$\varepsilon$$ is 1 for odd $$p$$ and 0 for even $$p$$, and $$r\ge0$$ is the number of stages that this count does not explain. The *middle-cut bound* sets $$r=0$$ and replaces each dimension by its lower bound $$d(j)$$,
with $$j=k$$ for the columns and $$j=p-1-k$$ for the rows.

- For explicit methods, $$d(j)=\max(0,j-1,2j-5)$$.
- For DIRK methods, $$d(j)=\max(0,j-2,2j-7)$$. This is the explicit bound evaluated at $$j-1$$.
  A nonzero diagonal entry in $$A$$ can delay the first nonzero defect from degree 2 to degree 3
  (see [Lemmas 4 and E in the DIRK proof]({{ site.blob }}realization/dirk/lower/NOTES.md)).

Each bar shows the stages above this bound. Blue gives $$\dim F_k-d(k)$$,
orange gives $$\dim\hat F_{p-1-k}-d(p-1-k)$$, and gray gives $$r$$.

For explicit methods of orders 8 to 10, 14 and from order 16 on, better lower bounds were proved by other arguments, which do not give a minimum for each of the two dimensions. The black line marks the best lower bound known. The stages below the line are needed; the stages above it are the ones that might be saved by better methods.

**What to see.**
- At orders 8, 9 and 10 the methods have one stage more than the bound of the middle cut, in the columns, and the theorems for these orders (see the page [Lower bounds]({{ '/lower-bounds/' | relative_url }})) show that this stage is needed. At orders 11 to 13 the explicit methods have exactly as many stages as the bound of the middle cut, so they have the fewest stages possible. At order 14 the method again has one stage more, and a separate, computer-assisted proof shows that this stage is needed.
- At orders 14 to 16 the stages above the bound of the cut are only in the columns. From order 17 on they are in both columns and rows, but in general not in equal parts: the split is 7 to 1 at order 20, 20 to 19 at order 31 and 24 to 26 at order 33.
- The lower panel places DIRK order $$p+2$$ below explicit order $$p$$. Increasing the order by two raises both dimension indices by one, exactly offsetting the shift in $$d$$. For example, at explicit order 12 and DIRK order 14 the dimension bounds are 7 for the columns and 5 for the rows. The $$k+1$$ term increases from 7 to 8, so the stage bound increases from 19 to 20.
- For the DIRK orders shown, the middle-cut bound is the best lower bound known. The number of stages above it is the same as for the explicit methods for $$p=12$$ to 17. For $$p=18$$, 19 and 20 the DIRK methods have one stage fewer above it.

**Status.** The lower bounds are proved (high-order-RK-AI, 2026, not peer reviewed). The proof for explicit order 14 uses a computer-assisted case analysis. The split belongs to these particular methods; other methods with the same number of stages could have another one. The agreement between explicit and DIRK methods is an observation about the best methods known now.

## 3. Equal nodes near both ends

![Stages with equal nodes, counted from the start and from the end]({{ '/assets/structure/f08_equal_nodes.svg' | relative_url }})

**What is shown.** Each row is one explicit method. Joined stages have the same node $$c_i$$. The left half counts the stages from the start, and the right half from the end, so 4′ and 5′ are the fourth and the fifth stage from the end.

**What to see.**
- Stages 4 and 5 counted from the end have equal nodes in every method shown.
- Stages 4 and 5 counted from the start have equal nodes in all methods except those of orders 9, 10, 20 and 21.
- Many other pairs repeat from one method to the next. Some of them are there because the long methods contain shorter ones: the last pair of the 19-stage method of order 12, stages 15 and 16, appears again in the method of order 23, and the pairs of the 39-stage method of order 18 appear again at orders 32 and 33.
- In the methods with more than 96 stages, the middle stages are left out of the figure; none of them has the same node as another stage.

**What is proved.** The opening lemma (high-order-RK-AI, 2026) assumes a *minimal generalized tableau*
of order $$p\ge8$$ over a field of characteristic zero. A generalized tableau keeps $$A$$ strictly lower
triangular and allows the word conditions for linear problems to start with any column $$\eta$$ satisfying
$$A\eta=C\eta$$ in place of $$\mathbf 1$$.
Minimality means having the fewest stages among all such tableaux of order $$p$$ over the same field.
If also $$\dim F_j=j-1$$ for $$1\le j\le4$$, the lemma gives $$c_4=c_5\ne0$$. The first four stages then
supply a quadrature formula exact through degree 3 from 0 to $$c_4$$.

**What is observed.** The four exceptions have $$\dim F_4=4$$. All other methods shown have $$\dim F_4=3$$.
These measurements alone cannot establish minimality. At the other end, the lemma applies by reflection
under the same minimality assumption if $$bA=b(I-C)$$ and $$\dim\hat F_j=j-1$$ for $$1\le j\le4$$.
The figure reports equality at this end as an observation because these hypotheses have not been checked
for all the methods shown.

## 4. The second part uses few combinations of the first

![Rank of the blocks of the coefficient matrix]({{ '/assets/structure/f09_narrow.svg' | relative_url }})

**What is shown.** After $$m$$ stages have been computed, the later stages and the result use them only through certain linear combinations. The number of independent combinations is the rank of the block with rows $$>m$$ and columns $$\le m$$ of the matrix $$A$$ with $$b$$ added as the last row. The upper panel shows this rank for the 60-stage method of order 23. The gray line is the largest rank that the size of the block allows.

**What to see.** The rank has a minimum between the two parts of the method. After 26 stages, only 7 combinations of these 26 stages are used by the remaining 34 stages and the result. Four more stages complete the first part, and the rank is then 11. This is the degree of the dense output: the second part uses the first part only through the dense output, a polynomial of degree 11 with a known value at the start of the step.

The lower panel shows the same for the two-part methods, of orders 20 to 33. The dark bars are the rank at the narrow place (6 to 10), and the total height is the degree of the dense output (9 to 17). Both grow slowly with the order. In every one of these methods the narrow place comes just before the last stages of the first part.

**Status.** The construction suggests these numbers. They were computed for all 14 methods, not proved. Methods of lower order, the methods of orders 18 and 19 (built from both ends) and DIRK methods also have narrow places, which are not explained. For example, after 14 of the 39 stages of the method of order 18, only 5 combinations are used later.

## 5. Nonlinear problems add no new errors in these methods

![Dimension of the space of defects of all trees]({{ '/assets/structure/f10_trees.svg' | relative_url }})

**What is shown.** For nonlinear problems there is one order condition for every rooted tree, far more than for linear problems. The additional conditions involve componentwise products of vectors, such as $$(Ac)\cdot(Ac)$$. Their defects are defined as before. The figure shows the dimension of the space spanned by the defects of all products of trees with at most $$k$$ vertices.
- Left: the method of order 23 with 60 stages. The black line is the number of such defects, which grows very fast. The blue line is the dimension of the space that they span. The dashed line is the proven minimum.
- Right: two methods with 19 stages. One has order 12 for all problems (blue). The other was made for linear problems only, where it has order 12 (orange).

**What to see.** In the methods that have their full order for nonlinear problems, all trees together span no more dimensions than the words for linear problems alone. In the method made for linear problems only, they span more.

This may be related to the fact that at orders 12 and 13, methods for all problems need no more stages than methods for linear problems, although they satisfy many more conditions.

**Status.** This is an observation, not a theorem. It holds for all methods shown on this page, as far as their stored digits allow a test, and for all 116 files of methods of full order that could be tested in a survey of the repository on 2026-12-08. (87 other files were skipped, nearly all because they have too few digits, and 25 large files were not tested.) Of ten files of methods made for linear problems only, nine have larger spaces for trees; the tenth was tested only for part of the values of $$k$$. For large $$k$$ the equality is sometimes forced, because the order conditions limit the dimension. There is no proof and no counterexample.

## Data

The dimensions, orders, nodes and ranks were computed in high precision and compared with a second, independent
program, with no disagreement. For the largest methods the stored digits do not decide some dimensions at large
$$k$$; everything drawn in Sections 1 and 2 was compared. The programs, the sources of the methods and open questions
are in [`figures/structure/final/NOTES.md`]({{ site.blob }}figures/structure/final/NOTES.md).
