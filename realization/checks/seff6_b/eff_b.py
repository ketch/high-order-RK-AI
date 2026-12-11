# Checker B: square systems for effective order (own formulation, own code).
#
# Unknowns x = (a_ij for i = 2..s, j = 1..i-1 in that order; b_1..b_s; g(t) for t in FREE),
# where g is the conjugating character, in one of two forms:
#   form 'd'    : d * alpha = e * d          (Butcher and Sanz-Serna 1996, eq. (14); the author's form)
#   form 'beta' : alpha * beta = beta * e    (beta = d^(-1); the project's convention)
# g(.) = 0, g([.]) = 0, g([v]) = -g(v o .) for |v| >= 2 (g in the subgroup H_(p-2)), g free on FREE =
# trees of order 3..p-1 with root degree >= 2; g = 0 on order-p trees (they cancel).
# Equations: D(1) (j = 1..s), sum b - 1, and E(t) for trees of order 3..p with root degree >= 2.
# cat = True: caterpillar trees only (linear problems).

from trees_b import (trees_of_order, is_caterpillar, compose, gamma, graft, add_root_leaf,
                     root_degree, LEAF)


def tree_list(n, cat):
    return [t for t in trees_of_order(n) if (not cat or is_caterpillar(t))]


def free_trees(p, cat):
    out = []
    for n in range(3, p):
        out += [t for t in tree_list(n, cat) if root_degree(t) >= 2]
    return out


def eq_trees(p, cat):
    out = []
    for n in range(3, p + 1):
        out += [t for t in tree_list(n, cat) if root_degree(t) >= 2]
    return out


def aidx(s):
    return [(i, j) for i in range(2, s + 1) for j in range(1, i)]


def h_extend(freevals, p, cat, zero):
    """Character on all (caterpillar) trees of order <= p from its free values (dict)."""
    g = {LEAF: zero, graft(LEAF): zero}
    for n in range(3, p):
        for t in tree_list(n, cat):
            if root_degree(t) >= 2:
                g[t] = freevals[t]
        for t in tree_list(n, cat):
            if root_degree(t) == 1:
                g[t] = -g[add_root_leaf(t[0])]
    for t in tree_list(p, cat):
        g[t] = zero
    return g


class System:
    def __init__(self, s, p, cat, form):
        assert form in ('d', 'beta')
        self.s, self.p, self.cat, self.form = s, p, cat, form
        self.A = aidx(s)
        self.FREE = free_trees(p, cat)
        self.EQ = eq_trees(p, cat)
        self.alltrees = [t for n in range(1, p + 1) for t in tree_list(n, cat)]
        self.n_unk = len(self.A) + s + len(self.FREE)
        self.n_eq = s + 1 + len(self.EQ)
        self.names = (['a%d%d' % ij for ij in self.A] + ['b%d' % (i + 1) for i in range(s)] +
                      ['g' + str(k) for k in range(len(self.FREE))])

    def unpack(self, x, zero):
        s = self.s
        A = [[zero] * s for _ in range(s)]
        for k, (i, j) in enumerate(self.A):
            A[i - 1][j - 1] = x[k]
        na = len(self.A)
        b = list(x[na:na + s])
        fv = {t: x[na + s + k] for k, t in enumerate(self.FREE)}
        return A, b, fv

    def residual(self, x, zero, one, exact_inv_gamma, trees=None):
        """Returns the equations (list). exact_inv_gamma(t) gives 1/gamma(t) in the number type."""
        from trees_b import rk_character
        s, p, cat = self.s, self.p, self.cat
        A, b, fv = self.unpack(x, zero)
        eqs = []
        c = []
        for i in range(s):
            acc = zero
            for j in range(i):
                acc = acc + A[i][j]
            c.append(acc)
        for j in range(s):
            acc = zero
            for i in range(j + 1, s):
                acc = acc + b[i] * A[i][j]
            eqs.append(acc - b[j] * (one - c[j]))
        acc = zero
        for i in range(s):
            acc = acc + b[i]
        eqs.append(acc - one)
        alpha = rk_character(A, b, self.alltrees, zero, one)
        g = h_extend(fv, p, cat, zero)
        e = {t: zero + exact_inv_gamma(t) for t in self.alltrees}
        for t in (self.EQ if trees is None else trees):
            if self.form == 'd':
                E = compose(g, alpha, t) - compose(e, g, t)
            else:
                E = compose(alpha, g, t) - compose(g, e, t)
            eqs.append(E)
        return eqs
