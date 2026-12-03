"""Structured parametrization of explicit RK methods modeled on Moenius's 13-stage order-9 method.

A design fixes:
  s, p                 stages and target order;
  weighted             stages (1-based) with b_i allowed nonzero; all other b_i = 0;
  q[i]                 classical stage order imposed at stage i:  sum_j a_ij c_j^(k-1) = c_i^k / k,
                       k = 1..q[i]  (k = 1 is the row-sum condition c = A 1);
  zeros                set of (i, j) with a_ij = 0 imposed;
  ties                 groups of stages that share one node;
  fixed_nodes          {stage: value}; stage 1 always has c_1 = 0. By default c_s = 1 and c_2 = 1.
                       (c_2 = 1: Khashin 2009, Prop. 3.11, under C(2) at stages >= 3 and D(1) the
                       order does not depend on c_2; see RESULTS.md for a check.)
Built in exactly:
  * the stage-order conditions, row by row. For row i let V_i (q_i x n_i) be the Vandermonde matrix of
    the nodes of the allowed columns and r_i = (c_i^k / k).
    - rows="pivot" (default): q_i pivot columns are solved for, the other entries are free
      parameters. pivot_from="first" (default) takes the first allowed columns with distinct nodes,
      i.e. columns 1 and 2 (nodes 0 and c_2, both fixed) when allowed, so C(2) rows are polynomial in
      the parameters. pivot_from="last" divides by differences of free nodes; it did much worse.
    - rows="project": a_i = z_i + V_i^T (V_i V_i^T)^(-1) (r_i - V_i z_i), the orthogonal projection
      of a free z_i onto {a : V_i a = r_i}; overparametrized by q_i per row. It did much worse.
    Rows with n_i == q_i are solved directly.
  * b (unless bfree=True). Let n_w be the number of distinct weighted nodes.
    - n_w <= p: at each distinct weighted node the total weight is the interpolatory quadrature
      weight on those nodes (degree of exactness n_w - 1; when n_w = p this is forced by the
      quadrature conditions b.c^k = 1/(k+1), k < p). When several weighted stages share a node, the
      split of that node's weight among them is free.
    - n_w > p: the weights of the weighted stages are the projection of a free vector z_b onto the
      quadrature conditions of degree p - 1, written in the shifted Legendre basis,
      sum_i b_i P_k(2 c_i - 1) = delta_k0, k = 0..p-1 (better conditioned than monomials).
    - bfree=True: b_i free at the weighted stages, 0 elsewhere; quadrature left to the residuals.
      This worked far better in calibration (QUADSTRUCT.md): the built-in weights are rational in the
      nodes, with poles where nodes meet.
Left as residuals:
  * the order conditions gamma(t) b.Phi(t) - 1 for all trees |t| <= p (rkorder.make_residual);
  * D(1): sum_i b_i a_ij - b_j (1 - c_j), j = 1..s, weighted by wD (0 drops it);
  * a soft bound mu * max(0, |x| - bound) on every entry of A and b (bound = inf drops it).
Parameters x_param: free node values (one per tie group / free stage), then the free row entries,
then the weight splits or the free weights.
Calibration and results: QUADSTRUCT.md.
"""
import numpy as np
import jax
import jax.numpy as jnp

from rkorder import make_residual

jax.config.update("jax_enable_x64", True)


class Design:
    def __init__(self, name, s, p, weighted, q, zeros=(), ties=(), fixed_nodes=None, c2=1.0,
                 last_one=True, rows="pivot", pivot_from="first", bfree=False):
        assert rows in ("pivot", "project") and pivot_from in ("first", "last")
        self.rows, self.pivot_from, self.bfree = rows, pivot_from, bfree
        self.name, self.s, self.p = name, s, p
        self.weighted = sorted(weighted)
        self.q = dict(q)                                   # stage -> q (default 1)
        self.zeros = set(zeros)
        fx = {1: 0.0, 2: c2}
        if last_one:
            fx[s] = 1.0
        if fixed_nodes:
            fx.update(fixed_nodes)
        self.fixed_nodes = fx
        # node groups: each stage belongs to exactly one group; a group is fixed or free
        tie_of = {}
        for g in ties:
            for i in g:
                assert i not in tie_of, f"stage {i} in two ties"
                tie_of[i] = tuple(sorted(g))
        groups = []
        seen = set()
        for i in range(1, s + 1):
            if i in seen:
                continue
            g = tie_of.get(i, (i,))
            seen.update(g)
            vals = {fx[j] for j in g if j in fx}
            assert len(vals) <= 1, f"conflicting fixed nodes in tie {g}"
            groups.append((g, vals.pop() if vals else None))
        self.groups = groups
        self.node_group = {i: k for k, (g, _) in enumerate(groups) for i in g}
        # rows
        self.allowed = {}
        for i in range(2, s + 1):
            cols = [j for j in range(1, i) if (i, j) not in self.zeros]
            qi = self.q.get(i, 1)
            assert len(cols) >= qi, f"row {i}: {len(cols)} allowed columns < stage order {qi}"
            self.allowed[i] = cols
        # weighted node groups
        self.wgroups = []
        for k, (g, _) in enumerate(groups):
            st = [i for i in g if i in self.weighted]
            if st:
                self.wgroups.append((k, st))
        # parameter layout
        off = 0
        self.node_param = {}
        for k, (g, v) in enumerate(groups):
            if v is None:
                self.node_param[k] = off
                off += 1
        self.z_off = {}
        self.pivots = {}
        for i in range(2, s + 1):
            cols = self.allowed[i]
            qi = self.q.get(i, 1)
            # pivots: the first (or last) q_i allowed columns with distinct node groups. "first" uses
            # columns 1 and 2, whose nodes are fixed (0 and c_2), so C(2) is solved by a constant
            # matrix and the row stays polynomial in the parameters.
            piv, seen_g = [], set()
            for j in (cols if pivot_from == "first" else reversed(cols)):
                if len(piv) < qi and self.node_group[j] not in seen_g:
                    piv.append(j)
                    seen_g.add(self.node_group[j])
            assert len(piv) == qi, f"row {i}: fewer than {qi} allowed columns with distinct nodes"
            self.pivots[i] = sorted(piv)
            n = len(cols) if rows == "project" else len(cols) - qi
            if n > (0 if rows == "pivot" else qi):
                self.z_off[i] = (off, off + n)
                off += n
        self.split_off = {}
        self.bproj = len(self.wgroups) > p or bfree
        if self.bproj:
            self.bstages = [i for _, st in self.wgroups for i in st]
            self.b_off = (off, off + len(self.bstages))
            off += len(self.bstages)
        else:
            for k, st in self.wgroups:
                if len(st) > 1:
                    self.split_off[k] = (off, off + len(st) - 1)
                    off += len(st) - 1
        self.nparams = off

    def summary(self):
        lines = [f"design {self.name}: s={self.s} p={self.p} params={self.nparams}",
                 f"  weighted stages {self.weighted}; distinct weighted nodes {len(self.wgroups)}",
                 f"  stage orders {[self.q.get(i, 1) for i in range(1, self.s + 1)]}",
                 f"  zeros {sorted(self.zeros)}",
                 f"  node groups {[(g, v) for g, v in self.groups]}"]
        return "\n".join(lines)


def build(d, x):
    """x (parameters) -> A (s x s), b (s), c (s); jnp arrays."""
    s = d.s
    gvals = []
    for k, (g, v) in enumerate(d.groups):
        gvals.append(x[d.node_param[k]] if v is None else jnp.asarray(v, dtype=x.dtype))
    c = jnp.stack([gvals[d.node_group[i]] for i in range(1, s + 1)])
    A = jnp.zeros((s, s), dtype=x.dtype)
    for i in range(2, s + 1):
        cols = d.allowed[i]
        qi = d.q.get(i, 1)
        cj = c[jnp.array(cols) - 1]
        V = jnp.stack([cj ** k for k in range(qi)])                  # q x n
        r = jnp.stack([c[i - 1] ** (k + 1) / (k + 1) for k in range(qi)])
        if d.rows == "pivot":
            pv = [cols.index(j) for j in d.pivots[i]]
            fr = [k for k in range(len(cols)) if k not in pv]
            row = jnp.zeros(len(cols), dtype=x.dtype)
            rhs = r
            if i in d.z_off:
                a0, a1 = d.z_off[i]
                z = x[a0:a1]
                row = row.at[jnp.array(fr)].set(z)
                rhs = r - V[:, jnp.array(fr)] @ z
            row = row.at[jnp.array(pv)].set(jnp.linalg.solve(V[:, jnp.array(pv)], rhs))
        elif i in d.z_off:
            a0, a1 = d.z_off[i]
            z = x[a0:a1]
            row = z + V.T @ jnp.linalg.solve(V @ V.T, r - V @ z)
        else:
            row = jnp.linalg.solve(V, r)
        A = A.at[i - 1, jnp.array(cols) - 1].set(row)
    if d.bfree:
        bs = jnp.array(d.bstages) - 1
        return A, jnp.zeros(s, dtype=x.dtype).at[bs].set(x[d.b_off[0]:d.b_off[1]]), c
    if d.bproj:
        bs = jnp.array(d.bstages) - 1
        cb = c[bs]
        u = 2 * cb - 1
        P = [jnp.ones_like(u), u]
        for k in range(1, d.p - 1):                      # Bonnet recursion
            P.append(((2 * k + 1) * u * P[k] - k * P[k - 1]) / (k + 1))
        V = jnp.stack(P[:d.p])                           # p x n
        rhs = jnp.zeros(d.p, dtype=x.dtype).at[0].set(1.0)
        z = x[d.b_off[0]:d.b_off[1]]
        bw = z + V.T @ jnp.linalg.solve(V @ V.T, rhs - V @ z)
        return A, jnp.zeros(s, dtype=x.dtype).at[bs].set(bw), c
    # interpolatory quadrature weights on the distinct weighted nodes: W_m = int_0^1 l_m(t) dt with
    # the Lagrange basis l_m, integrated exactly by Gauss-Legendre (the monomial Vandermonde solve
    # lost about 6 digits at Moenius's near-coincident nodes 0.748, 0.75)
    wn = jnp.stack([gvals[k] for k, _ in d.wgroups])
    n = len(d.wgroups)
    tg, wg = np.polynomial.legendre.leggauss(n // 2 + 1)
    tg, wg = (tg + 1) / 2, wg / 2
    W = []
    for m in range(n):
        others = [k for k in range(n) if k != m]
        num = jnp.prod(jnp.stack([tg - wn[k] for k in others]), axis=0) if others else jnp.ones(len(tg))
        den = jnp.prod(jnp.stack([wn[m] - wn[k] for k in others])) if others else 1.0
        W.append(jnp.sum(wg * num) / den)
    W = jnp.stack(W)
    b = jnp.zeros(s, dtype=x.dtype)
    for m, (k, st) in enumerate(d.wgroups):
        if len(st) == 1:
            b = b.at[st[0] - 1].set(W[m])
        else:
            a0, a1 = d.split_off[k]
            sp = x[a0:a1]
            vals = jnp.concatenate([sp, W[m:m + 1] - jnp.sum(sp, keepdims=True)])
            b = b.at[jnp.array(st) - 1].set(vals)
    return A, b, c


def make(d, wD=1.0, bound=np.inf, mu=1.0):
    """Returns (F, J, to_x, nord): residual, Jacobian, map params -> (A lower, b), number of order rows."""
    f_order, _, ts = make_residual(d.s, d.p, weighted=True)
    il = np.tril_indices(d.s, -1)

    def to_x(x):
        A, b, _ = build(d, x)
        return jnp.concatenate([A[il], b])

    def full(x):
        A, b, c = build(d, x)
        y = jnp.concatenate([A[il], b])
        out = [f_order(y)]
        if wD:
            out.append(wD * (b @ A - b * (1 - c)))
        if np.isfinite(bound):
            out.append(mu * jnp.maximum(0.0, jnp.abs(y) - bound))
        return jnp.concatenate(out)

    return jax.jit(full), jax.jit(jax.jacfwd(full)), jax.jit(to_x), len(ts)


def from_tableau(d, A, b):
    """Parameters reproducing a tableau that satisfies the design (z_i = row i itself, splits = b)."""
    c = A.sum(1)
    x = np.zeros(d.nparams)
    for k, off in d.node_param.items():
        x[off] = c[d.groups[k][0][0] - 1]
    for i, (a0, a1) in d.z_off.items():
        cols = d.allowed[i] if d.rows == "project" else [j for j in d.allowed[i] if j not in d.pivots[i]]
        x[a0:a1] = A[i - 1, np.array(cols) - 1]
    for k, (a0, a1) in d.split_off.items():
        st = dict(d.wgroups)[k]
        x[a0:a1] = b[np.array(st[:-1]) - 1]
    if d.bproj:
        x[d.b_off[0]:d.b_off[1]] = b[np.array(d.bstages) - 1]
    return x


def random_start(d, rng, zscale=0.3, node_range=(0.0, 1.0)):
    x = np.zeros(d.nparams)
    for k, off in d.node_param.items():
        x[off] = rng.uniform(*node_range)
    for i, (a0, a1) in d.z_off.items():
        x[a0:a1] = rng.normal(scale=zscale, size=a1 - a0)
    for k, (a0, a1) in d.split_off.items():
        x[a0:a1] = rng.uniform(-0.5, 0.5, a1 - a0)
    if d.bproj:
        n = d.b_off[1] - d.b_off[0]
        x[d.b_off[0]:d.b_off[1]] = rng.uniform(-0.2, 0.4, n) / n * 3
    return x


# ---------------------------------------------------------------------------------------------
# designs

MOENIUS_C3 = 0.87695938265476     # c_3 of Moenius's method at embedding 10 (analysis/moenius_structure.txt)
MOENIUS_C4 = 0.24                 # his chosen rational value 6/25


def moenius13(tie=True, col2=True, c2=1.0, fix34=False, **kw):
    """Moenius's 13-stage structure: b_2 = b_3 = b_4 = b_9 = 0; C(2) at stages 3, 4, 9 and C(3) at
    the weighted stages 5-8, 10-13; a_i2 = 0 at the C(3) stages (col2); c_4 = c_9 = c_10 (tie)."""
    s = 13
    weighted = [1, 5, 6, 7, 8, 10, 11, 12, 13]
    q = {2: 1, 3: 2, 4: 2, 9: 2}
    q.update({i: 3 for i in weighted if i > 1})
    zeros = {(i, 2) for i in weighted if i > 2} if col2 else set()
    ties = [(4, 9, 10)] if tie else []
    name = "moenius13" + ("" if tie else "_notie") + ("" if col2 else "_col2free") + ("_fix34" if fix34 else "")
    name += "".join(f"_{k}{v}" for k, v in sorted(kw.items()))
    fixed = {3: MOENIUS_C3, 4: MOENIUS_C4} if fix34 else None
    return Design(name, s, 9, weighted, q, zeros, ties, fixed_nodes=fixed, c2=c2, **kw)


def delete_stage(d, j, name=None):
    """The (s-1)-stage design obtained from d by deleting stage j (1-based) and renumbering.
    Fixed node values move with their stages; stage 1 keeps c_1 = 0. Raises AssertionError if the
    result is inconsistent (a row with fewer allowed columns than its stage order)."""
    assert 1 < j <= d.s
    new = lambda i: i if i < j else i - 1
    s = d.s - 1
    weighted = [new(i) for i in d.weighted if i != j]
    q = {new(i): v for i, v in d.q.items() if i != j}
    zeros = {(new(i), new(k)) for i, k in d.zeros if j not in (i, k)}
    ties = []
    for g, _ in d.groups:
        g2 = [new(i) for i in g if i != j]
        if len(g2) > 1:
            ties.append(tuple(g2))
    fixed = {}
    for g, v in d.groups:
        if v is not None:
            for i in g:
                if i != j:
                    fixed[new(i)] = v
    fixed.pop(1, None)
    fixed.pop(2, None)
    c2 = d.fixed_nodes.get(2) if j != 2 else None
    assert c2 is not None, "stage 2 removed: no fixed c_2"
    dd = Design(name or f"{d.name}_del{j}", s, d.p, weighted, q, zeros, ties, fixed_nodes=fixed,
                c2=c2, last_one=False, rows=d.rows, pivot_from=d.pivot_from, bfree=d.bfree)
    return dd


def khashin(s, q_weighted=2, **kw):
    """Khashin-like structure: b_2 = 0, all other stages weighted, C(q_weighted) at stages >= 3
    (stage 2 has only c_2 = a_21). No zeros, no ties. With q_weighted = 2 this is the family of
    reduced.py without Khashin's level-3 formula (which is left to the search)."""
    weighted = [1] + list(range(3, s + 1))
    q = {2: 1}
    q.update({i: q_weighted for i in range(3, s + 1)})
    tag = "".join(f"_{k}{v}" for k, v in sorted(kw.items()))
    return Design(f"khashin{s}_C{q_weighted}{tag}", s, 9, weighted, q, **kw)


DESIGNS = {}


def _register():
    for tie in (True, False):
        for col2 in (True, False):
            d = moenius13(tie, col2)
            DESIGNS[d.name] = d
            for j in range(2, 14):  # noqa
                try:
                    dd = delete_stage(d, j)
                except AssertionError:
                    continue
                DESIGNS[dd.name] = dd
    # 12-stage designs: one stage deleted from the 13-stage Moenius design with c_3, c_4 fixed and b free
    for tie in (True, False):
        d = moenius13(tie, fix34=True, bfree=True)
        for j in range(3, 14):
            try:
                dd = delete_stage(d, j)
            except AssertionError:
                continue
            DESIGNS[dd.name] = dd
    for kw in ({}, {"bfree": True}, {"pivot_from": "last"}, {"bfree": True, "pivot_from": "last"}):
        for s_ in (12, 13):
            d = khashin(s_, **kw)
            DESIGNS[d.name] = d
        for tie in (True, False):
            for fix34 in (False, True):
                d = moenius13(tie, fix34=fix34, **kw)
                DESIGNS[d.name] = d


_register()


def make_fast(d, wD=1.0, bound=np.inf, mu=1.0):
    """Same residual as make(), but the order conditions and their Jacobian come from the numba
    kernel rkjit.TriJac (Zhang's instruction table); the parametrization x(z), D(1) and the bound
    terms and their derivatives come from JAX. Jacobian = [J_order(x(z)) dx/dz; d(extras)/dz].
    Returns (F, J, to_x, nord) like make(); F and J return fresh numpy arrays."""
    from rkjit import TriJac, residual_fn
    tj = TriJac(d.s, d.p)
    fo = residual_fn(tj)
    il = np.tril_indices(d.s, -1)
    m = d.s * (d.s - 1) // 2 + d.s

    def aux(x):
        A, b, c = build(d, x)
        y = jnp.concatenate([A[il], b])
        out = [y]
        if wD:
            out.append(wD * (b @ A - b * (1 - c)))
        if np.isfinite(bound):
            out.append(mu * jnp.maximum(0.0, jnp.abs(y) - bound))
        return jnp.concatenate(out)

    auxf = jax.jit(aux)
    both = jax.jit(lambda x: (aux(x), jax.jacfwd(aux)(x)))

    def F(x):
        v = np.asarray(auxf(x))
        return np.concatenate([fo(v[:m]), v[m:]])

    def J(x):
        v, Jv = (np.asarray(a) for a in both(x))
        _, Jo = tj(v[:m])
        return np.vstack([Jo @ Jv[:m], Jv[m:]])

    to_x = jax.jit(lambda x: aux(x)[:m])
    return F, J, to_x, len(tj.w)
