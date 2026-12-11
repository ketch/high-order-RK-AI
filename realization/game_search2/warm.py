"""Beam search (search2.py) warm-started from the exact 15-stage opening of the record finish end, transferred
to the game modulo P (transfer.py).

usage: python warm.py OPENING.json k B seed lam ms nrep nfresh special Lmode [out.json] [nprefix]
  The same arguments as search2.py after k; GS_MACRO, GS_TARGET as there. nprefix (default 15): use the first
  nprefix stages of the opening (11..15).
"""
import sys
import numpy as np
from transfer import opening, to_state
import search2


def main():
    a = sys.argv
    fn, k, B, seed, lam = a[1], int(a[2]), int(a[3]), int(a[4]), float(a[5])
    ms = [int(x) for x in a[6].split(",")]
    nrep, nfresh, special, Lmode = int(a[7]), int(a[8]), int(a[9]), int(a[10])
    out = a[11] if len(a) > 11 and a[11] != "-" else None
    npre = int(a[12]) if len(a) > 12 else 15
    rng = np.random.default_rng(seed)
    A, c, z, pt = opening(fn)
    A, c, z = A[:npre, :npre], c[:npre], z[:npre]
    S, h, d = to_state(A, c, z, k, rng)
    print(f"warm start: {S.n} stages, orders {S.h}, dims {S.dims()}", flush=True)
    best, el = search2.beam(k, B, seed, lam, ms, nrep, nfresh, special, Lmode, init=[S], rng=rng)
    search2.report(best, k, el, a[1:13], out)


if __name__ == "__main__":
    main()
