"""The tableau defined by the MIDPOINTS of ChatGPT's factored archive (the numerical form its README recommends:
factored.py uses the midpoints of the stored balls), built in balls with own code (reader, Lemma A
realization, join of o100.py), and compared with the rebuilt exact tableau.
Usage: python3 archmid.py PREC ZIP REBUILD_PKL OUT_PKL"""
import pickle
import sys
import zipfile

from flint import arb, ctx, fmpq

import o100
from o100 import log
from ballrun import MovesSystem, summarize


def main():
    ctx.prec = int(sys.argv[1])
    with zipfile.ZipFile(sys.argv[2]) as zf:
        fw = zf.read("forward.moves").decode().splitlines()
        ad = zf.read("adjoint.moves").decode().splitlines()
    MF, MA = MovesSystem(fw, False, mid=True), MovesSystem(ad, True, mid=True)
    log("archive midpoints realized; terminal row exact zeros (one-based):",
        [l + 1 for l, t in enumerate(MA.Rw[-1]) if t.is_zero()])
    pool = o100.marks_pool()
    A, b, nodes, h3 = o100.join(MF, [0] + list(range(370, 380)), pool, MA)
    summarize(A, b, nodes, "archive midpoints")
    log("largest enclosure radius of an entry of A, b: %s" % max((arb(t.rad()) for r in A + [b] for t in r),
                                                                key=lambda u: u.mid()).str(5))
    d = pickle.load(open(sys.argv[3], "rb"))
    val = lambda me: arb(me[0]) * arb(2) ** me[1] if me[0] else arb(0)
    worst_rel, worst_abs, wb = arb(0), arb(0), arb(0)
    for i in range(len(b)):
        for j in range(i):
            e = abs(A[i][j] - val(d["A"][i][j]))
            if e.upper() > worst_abs:
                worst_abs = e.upper()
            r = (e / max(arb(1), abs(A[i][j]))).upper()
            if r > worst_rel:
                worst_rel = r
        e = abs(b[i] - val(d["b"][i]))
        if e.upper() > wb:
            wb = e.upper()
    log("archive-midpoint tableau vs rebuild (rebuild midpoints, enclosure radius <= 1.2e-530): max |a diff| <= %s, "
        "max |a diff| / max(1,|a|) <= %s, max |b diff| <= %s" % (worst_abs.str(5), worst_rel.str(5), wb.str(5)))
    mid = lambda t: tuple(map(int, t.mid().man_exp()))
    pickle.dump(dict(A=[[mid(t) for t in r] for r in A], b=[mid(t) for t in b], nodes=[str(x) for x in nodes]),
                open(sys.argv[4], "wb"))
    log("done")


if __name__ == "__main__":
    main()
