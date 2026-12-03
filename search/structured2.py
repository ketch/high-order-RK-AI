"""Structured search with the stage-order conditions satisfied by construction.

Design (same dict format as structured.py / designs.py): node[i] fixed or None (free), weighted[i],
order[i] = imposed stage order q_i (Stepanov Def. 4.2), D1 flag.

Parametrization. Stage order q_i at stage i means sum_j a_ij Phi_j(t) = c_i^{|t|}/t! for all trees
|t| <= q_i (|t| = 1 gives the row sum c_i). For fixed earlier rows these are linear in row i:
M_i a_i = r_i. We set  a_i = M_i^+ r_i + (I - M_i^+ M_i) z_i  with free z_i, and add the
consistency residual M_i a_i - r_i (zero whenever the system is solvable). Free nodes are
parameters. The weights b: b_i = 0 at unweighted stages; at each distinct weighted node the
stages there share the quadrature weight of that node (one free split parameter per extra stage).

Residuals: order conditions gamma(t) b.Phi(t) - 1 for |t| <= p, consistency residuals, and D(1)
if requested.
"""
import os
import sys
import time

import numpy as np
import jax
import jax.numpy as jnp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import all_trees, gamma, order, trees  # noqa: E402

jax.config.update("jax_enable_x64", True)


def node_groups(design, tol=1e-12):
    """Distinct fixed weighted nodes -> list of stages (0-based)."""
    groups = []
    for i, (v, w) in enumerate(zip(design["node"], design["weighted"])):
        if not w:
            continue
        assert v is not None, "weighted stages need fixed nodes in this parametrization"
        for g in groups:
            if abs(g[0] - v) < tol:
                g[1].append(i)
                break
        else:
            groups.append([float(v), [i]])
    return groups


def quad_weights(nodes):
    nodes = np.asarray(nodes)
    n = len(nodes)
    V = np.vander(nodes, n, increasing=True).T
    return np.linalg.solve(V, 1.0 / np.arange(1, n + 1))


def sequential_guess(design, small, rng, scale=0.3):
    """Starting tableau for consistent_point (opt-in with design["cp_method"] = "seq").

    Row i's stage-order equations are linear given rows < i: M_i a_i = r_i. Each row is set to the
    least-squares solution plus a random null-space component (scale), with free nodes drawn in (0.05,
    0.95). Rows whose systems are inconsistent keep their least-squares residual; the global solve in
    consistent_point then removes it."""
    s = len(design["node"])
    A = np.zeros((s, s))
    c = np.array([rng.uniform(0.05, 0.95) if v is None else float(v) for v in design["node"]])
    c[0] = 0.0
    phi = {t: np.zeros(s) for t in small}
    for t in small:
        phi[t][0] = 1.0 if t == () else 0.0
    for i in range(1, s):
        ct = [t for t in small if order(t) <= design["order"][i]]
        M = np.array([phi[t][:i] for t in ct])
        r = np.array([c[i] ** order(t) / gamma(t) for t in ct])
        a, *_ = np.linalg.lstsq(M, r, rcond=None)
        _, sv, Vt = np.linalg.svd(M)
        rank = int(np.sum(sv > 1e-10 * max(1.0, sv[0])))
        N = Vt[rank:].T
        if N.shape[1]:
            a = a + N @ rng.normal(scale=scale, size=N.shape[1])
        A[i, :i] = a
        for t in sorted(small, key=order):
            v = 1.0
            for u in t:
                v *= a @ phi[u][:i]
            phi[t][i] = v
    return A


def consistent_point(design, small, rng, tries=20):
    """An explicit tableau A satisfying the node and stage-order constraints of the design (b ignored)."""
    s = len(design["node"])
    il = np.tril_indices(s, -1)
    fixed = [(i, float(v)) for i, v in enumerate(design["node"]) if v is not None and i > 0]

    def resid(x):
        A = jnp.zeros((s, s)).at[il].set(x)
        c = A.sum(axis=1)
        phi = {}
        out = []
        for t in sorted(small, key=order):
            v = jnp.ones(s)
            for u in t:
                v = v * (A @ phi[u])
            phi[t] = v
        for i in range(1, s):
            for t in small:
                if 2 <= order(t) <= design["order"][i]:
                    out.append(gamma(t) * (A @ phi[t])[i] - c[i] ** order(t))
        out += [c[i] - v for i, v in fixed]
        return jnp.stack(out)
    f = jax.jit(resid)
    J = jax.jit(jax.jacfwd(resid))
    if design.get("cp_method") == "incr":
        return incremental_point(design, small, rng)
    seq = design.get("cp_method") == "seq"
    tries = design.get("cp_tries", tries)
    for _ in range(tries):
        if seq:
            x0 = sequential_guess(design, small, rng)[il]
        else:
            x0 = rng.normal(scale=0.3, size=len(il[0]))
        res = least_squares(lambda x: np.asarray(f(x)), x0, jac=lambda x: np.asarray(J(x)), method="trf",
                            xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        if np.max(np.abs(f(res.x))) < 1e-13:
            A = np.zeros((s, s))
            A[il] = res.x
            return A
    if design.get("cp_fallback") == "incr":
        return incremental_point(design, small, rng)
    raise RuntimeError("no point satisfying the structural constraints was found")


def _cp_functions(design, small):
    """Residual of the node and stage-order constraints of a design, and its Jacobian (JAX)."""
    s = len(design["node"])
    il = np.tril_indices(s, -1)
    fixed = [(i, float(v)) for i, v in enumerate(design["node"]) if v is not None and i > 0]

    def resid(x):
        A = jnp.zeros((s, s)).at[il].set(x)
        c = A.sum(axis=1)
        phi = {}
        out = [jnp.zeros(1)]
        for t in sorted(small, key=order):
            v = jnp.ones(s)
            for u in t:
                v = v * (A @ phi[u])
            phi[t] = v
        for i in range(1, s):
            for t in small:
                if 2 <= order(t) <= design["order"][i]:
                    out.append(jnp.atleast_1d(gamma(t) * (A @ phi[t])[i] - c[i] ** order(t)))
        out += [jnp.atleast_1d(c[i] - v) for i, v in fixed]
        return jnp.concatenate(out)
    return jax.jit(resid), jax.jit(jax.jacfwd(resid))


def incremental_point(design, small, rng, row_tries=8, restarts=6, tol=1e-13, verbose=False):
    """Fallback for consistent_point (opt-in with design["cp_fallback"] = "incr").

    Solves the constraints of stages 1..K for K = 2, 3, ..., s in turn. The start for stages 1..K is
    the solution for stages 1..K-1 plus a new row K from least squares on its own stage-order equations
    (plus a random null-space component; a random node in (0.05, 0.95) if the node is free). If no
    start for row K converges (row_tries), the construction restarts from K = 2 (restarts)."""
    s = len(design["node"])
    fns = {}
    for _ in range(restarts):
        A = np.zeros((1, 1))
        ok = True
        for K in range(2, s + 1):
            dK = dict(design, node=design["node"][:K], order=design["order"][:K])
            if K not in fns:
                fns[K] = _cp_functions(dK, small)
            f, J = fns[K]
            il = np.tril_indices(K, -1)
            # values Phi_j(t) of the current prefix
            phi = {t: np.zeros(K - 1) for t in small}
            for t in sorted(small, key=order):
                v = np.ones(K - 1)
                for u in t:
                    v = v * (A @ phi[u])
                phi[t] = v
            i = K - 1
            ct = [t for t in small if order(t) <= design["order"][i]]
            M = np.array([phi[t] for t in ct])
            found = None
            for _ in range(row_tries):
                ci = rng.uniform(0.05, 0.95) if design["node"][i] is None else float(design["node"][i])
                r = np.array([ci ** order(t) / gamma(t) for t in ct])
                a, *_ = np.linalg.lstsq(M, r, rcond=None)
                _, sv, Vt = np.linalg.svd(M)
                rank = int(np.sum(sv > 1e-10 * max(1.0, sv[0])))
                if Vt.shape[0] > rank:
                    a = a + Vt[rank:].T @ rng.normal(scale=0.3, size=Vt.shape[0] - rank)
                B = np.zeros((K, K))
                B[:K - 1, :K - 1] = A
                B[i, :i] = a
                x0 = B[il]
                if np.max(np.abs(f(x0))) < tol:
                    found = B
                    break
                # pin the new node c_K (the last K-1 entries of x are row K) so that the solve cannot
                # drift to degenerate points such as all nodes 0; earlier free nodes may move
                pin = np.zeros(len(x0))
                pin[-(K - 1):] = 1.0
                res = least_squares(lambda x: np.append(np.asarray(f(x)), pin @ x - ci), x0,
                                    jac=lambda x: np.vstack([np.asarray(J(x)), pin]),
                                    method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
                if np.max(np.abs(f(res.x))) < tol:
                    found = np.zeros((K, K))
                    found[il] = res.x
                    break
            if found is None:
                if verbose:
                    print("incremental_point: no solution for stages 1..%d" % K, flush=True)
                ok = False
                break
            A = found
        if ok:
            return A
    raise RuntimeError("no point satisfying the structural constraints was found (incremental builder)")


class System:
    def __init__(self, design, p):
        self.design = design
        s = self.s = len(design["node"])
        self.p = p
        self.ts = all_trees(p)
        self.g = np.array([gamma(t) for t in self.ts], dtype=float)
        qmax = max(design["order"])
        self.small = [t for n in range(1, qmax + 1) for t in trees(n)]      # trees used in constraints
        self.free_nodes = [i for i in range(1, s) if design["node"][i] is None]
        groups = node_groups(design)
        wts = quad_weights([v for v, _ in groups])
        self.groups = [(v, st, w) for (v, st), w in zip(groups, wts)]
        # probe: find, for each row, independent constraint rows and pivot columns (generic point)
        self.plan = {}
        self.A_probe = consistent_point(design, self.small, np.random.default_rng(12345))
        self._build(None, probe=self.A_probe)
        # parameter layout
        self.offsets = {}
        k = 0
        for i in range(1, s):
            nfree = i - len(self.plan[i][1])
            self.offsets[("z", i)] = (k, k + nfree)
            k += nfree
        for i in self.free_nodes:
            self.offsets[("c", i)] = (k, k + 1)
            k += 1
        for gi, (_, st, _) in enumerate(self.groups):
            n = len(st) - 1
            self.offsets[("b", gi)] = (k, k + n)
            k += n
        self.nparams = k
        self.res_jax = jax.jit(self._residual)          # reference (slow): all residuals in JAX
        self.jac_jax = jax.jit(jax.jacfwd(self._residual))
        self.build = jax.jit(self._build)
        # fast path (CLAUDE.md "Fast evaluation"): order conditions and their Jacobian from
        # rkjit (numba, Zhang's instruction table); JAX only for the parametrization x(z), the
        # consistency residuals and D(1), chained as J_order(x(z)) dx/dz.
        from rkjit import TriJac, residual_fn
        self.tj = TriJac(s, p)
        self._r_order = residual_fn(self.tj)
        self.nfull = s * (s - 1) // 2 + s
        self._small = jax.jit(self._small_fn)
        self._small_jac = jax.jit(jax.jacfwd(self._small_fn))

    def _small_fn(self, x):
        """[x_full (strict lower A row by row, then b), consistency residuals, D(1) residuals]."""
        A, b, c, cons = self._build(x)
        il = np.tril_indices(self.s, -1)
        out = [A[il], b, cons]
        if self.design.get("D1", True):
            out.append(b @ A - b * (1 - c))
        return jnp.concatenate(out)

    def res(self, x):
        v = np.asarray(self._small(x))
        return np.concatenate([self._r_order(v[:self.nfull]), v[self.nfull:]])

    def jac(self, x):
        v = np.asarray(self._small(x))
        D = np.asarray(self._small_jac(x))
        _, J = self.tj(np.ascontiguousarray(v[:self.nfull]))
        return np.vstack([J @ D[:self.nfull], D[self.nfull:]])

    def _build(self, x, probe=None):
        """probe: an s x s array satisfying the structural constraints; record self.plan from it."""
        import scipy.linalg as sla
        d, s = self.design, self.s
        cfix = np.array([0.0 if v is None else float(v) for v in d["node"]])
        c = jnp.asarray(cfix)
        for i in self.free_nodes:
            if probe is not None:
                c = c.at[i].set(probe[i].sum())
            else:
                a, _ = self.offsets[("c", i)]
                c = c.at[i].set(x[a])
        A = jnp.zeros((s, s))
        cons = []
        phi = {t: jnp.zeros(s).at[0].set(1.0 if t == () else 0.0) for t in self.small}
        for i in range(1, s):
            q = d["order"][i]
            ct = [t for t in self.small if order(t) <= q]
            M = jnp.stack([phi[t][:i] for t in ct])              # rows: trees, cols: j < i
            r = jnp.stack([c[i] ** order(t) / gamma(t) for t in ct])
            if probe is not None:
                Mn = np.asarray(M)
                # independent rows (greedy), then pivot columns by pivoted QR of those rows
                sel = []
                for k_ in range(len(ct)):
                    trial = sel + [k_]
                    if np.linalg.matrix_rank(Mn[trial], tol=1e-9 * max(1, np.abs(Mn).max())) == len(trial):
                        sel = trial
                if sel:
                    _, _, piv = sla.qr(Mn[sel], pivoting=True)
                    piv = sorted(piv[:len(sel)].tolist())
                else:
                    piv = []
                self.plan[i] = (sel, piv)
            sel, piv = self.plan[i]
            free = [j for j in range(i) if j not in piv]
            if probe is not None:
                zf = jnp.asarray(probe[i, free])
            else:
                a, b_ = self.offsets[("z", i)]
                zf = x[a:b_]
            row = jnp.zeros(i)
            if free:
                row = row.at[jnp.array(free)].set(zf)
            if sel:
                Ms = M[jnp.array(sel)]
                rhs = r[jnp.array(sel)] - (Ms[:, jnp.array(free)] @ zf if free else 0.0)
                row = row.at[jnp.array(piv)].set(jnp.linalg.solve(Ms[:, jnp.array(piv)], rhs))
            cons.append(M @ row - r)
            A = A.at[i, :i].set(row)
            for t in sorted(self.small, key=order):
                v = 1.0
                for u in t:
                    v = v * (row @ phi[u][:i])
                phi[t] = phi[t].at[i].set(v)
        b = jnp.zeros(s)
        for gi, (_, st, w) in enumerate(self.groups):
            if probe is not None:
                sp = jnp.asarray(np.full(len(st) - 1, w / len(st)))
            else:
                a, b_ = self.offsets[("b", gi)]
                sp = x[a:b_]
            vals = jnp.concatenate([sp, jnp.array([w]) - jnp.sum(sp, keepdims=True)])
            b = b.at[jnp.array(st)].set(vals)
        return A, b, c, jnp.concatenate(cons)

    def _residual(self, x):
        A, b, c, cons = self._build(x)
        s = self.s
        phi, Aphi = {}, {}

        def get_phi(t):
            if t not in phi:
                v = jnp.ones(s)
                for u in t:
                    v = v * get_Aphi(u)
                phi[t] = v
            return phi[t]

        def get_Aphi(t):
            if t not in Aphi:
                Aphi[t] = A @ get_phi(t)
            return Aphi[t]

        out = [self.g * jnp.stack([b @ get_phi(t) for t in self.ts]) - 1.0, cons]
        if self.design.get("D1", True):
            out.append(b @ A - b * (1 - c))
        return jnp.concatenate(out)

    def random_start(self, rng, scale=1.0):
        x = rng.normal(scale=scale, size=self.nparams) * 0.3
        for i in self.free_nodes:
            a, _ = self.offsets[("c", i)]
            x[a] = rng.uniform(0.05, 0.95)
        for gi, (_, st, w) in enumerate(self.groups):
            a, b_ = self.offsets[("b", gi)]
            x[a:b_] = w * rng.uniform(0, 1, b_ - a) / len(st)
        return x


def run(design, nstarts, seed, outdir, max_nfev=2000, name=None):
    os.makedirs(outdir, exist_ok=True)
    S = System(design, design["p"])
    nord = len(S.ts)
    fun = lambda x: np.asarray(S.res(x))
    jac = lambda x: np.asarray(S.jac(x))
    rng = np.random.default_rng(seed)
    name = name or design["name"]
    log = open(os.path.join(outdir, f"log2_{name}_seed{seed}.txt"), "a")
    x0 = S.random_start(rng)
    print(f"# {name} p={design['p']} residuals={len(fun(x0))} (order {nord}) params={S.nparams}",
          file=log, flush=True)
    found = 0
    for k in range(nstarts):
        if k:
            x0 = S.random_start(rng)
        t0 = time.time()
        res = least_squares(fun, x0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=max_nfev)
        r = fun(res.x)
        A, b, c, _ = S.build(res.x)
        mx_all, mx_ord = np.max(np.abs(r)), np.max(np.abs(r[:nord]))
        print(f"{k} max_all {mx_all:.3e} max_order {mx_ord:.3e} nfev {res.nfev} t {time.time() - t0:.1f}"
              f" max|A| {np.max(np.abs(np.asarray(A))):.2e} max|b| {np.max(np.abs(np.asarray(b))):.2e}",
              file=log, flush=True)
        if mx_all < 1e-9:
            found += 1
            np.savez(os.path.join(outdir, f"sol2_{name}_seed{seed}_{k}.npz"), A=np.asarray(A),
                     b=np.asarray(b), c=np.asarray(c), x=res.x)
    return found


if __name__ == "__main__":
    import designs
    name, nstarts, seed, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    d = designs.DESIGNS[name]
    print(f"{name}: {run(d, nstarts, seed, outdir)} solutions in {nstarts} starts")
