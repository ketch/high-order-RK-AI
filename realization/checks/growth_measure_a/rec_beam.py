"""Rerun growth_measure/beam.py unchanged (same RNG use), but record the top functional of every move,
so that the best play can be realized as an actual system (A, C, eta) by realize.py.

usage: python3 rec_beam.py ORIGDIR out.json  k B seed lam [maxdepth ...]   (arguments after out.json as for beam.py)
"""
import sys
import json
import runpy

orig, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, orig)
import numpy as np
import gen

Game0 = gen.Game


class TagList(list):
    pass


class RecGame(Game0):
    def __init__(self, k, seed=0):
        super().__init__(k, seed)
        self.moves = []

    def copy(self):
        g = RecGame.__new__(RecGame)
        g.k, g.rng, g.invs = self.k, self.rng, self.invs
        g.U = [u.copy() for u in self.U]
        g.nodes = list(self.nodes)
        g.orders = list(self.orders)
        g.moves = list(self.moves)
        return g

    def try_move(self, x, H, L):
        # verbatim copy of gen.Game.try_move, returning the functionals as an attribute of newU
        U = self.U
        if U[H].shape[0] == 0:
            return None
        S = gen.stack(self.W(H, x), U[L - 1] if L >= 1 else None)
        nu = self.rand_ann(S, H, U[H])
        if nu is None:
            return None
        K = gen.cut(U[H], nu)
        nus = {H: nu}
        h = H
        while h < self.k:
            W1 = self.W(h + 1, x)
            S1 = gen.stack(W1, K)
            if gen.rank(gen.stack(S1, U[h])) == gen.rank(S1):
                break
            nu1 = self.rand_ann(S1, h + 1, U[h])
            if nu1 is None:
                break
            h += 1
            K = gen.cut(U[h], nu1)
            nus[h] = nu1
        newU = TagList(U)
        for j in range(h + 1):
            v = nus[j] if j in nus else nu
            newU[j] = gen.cut(U[j], v)
        newU.nus = {int(j): [int(a) for a in nus[j]] for j in nus}
        newU.H = H
        return newU, h

    def apply(self, x, newU, h):
        self.moves.append({"x": int(x), "h": int(h), "H": int(newU.H), "nus": newU.nus})
        super().apply(x, list(newU), h)


gen.Game = RecGame
sys.argv = ["beam.py"] + sys.argv[3:]
g = runpy.run_path(orig + "/beam.py", run_name="__main__")
best = g["best"]
json.dump({"k": best.k, "P": gen.P, "nodes": [int(x) for x in best.nodes], "orders": [int(o) for o in best.orders],
           "d": best.d(), "moves": best.moves}, open(out, "w"))
