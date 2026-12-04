"""C4: recognize a high-precision tableau as an element of K^190 and write it exactly (certifier, 2026-12-04).

Input: a tableau in rkjit layout computed to many digits (exact_probe.py). For every entry x, PSLQ looks for
  q0 x + q1 + q2 s + q3 s^2 + q4 s^3 + q5 t + q6 s t + q7 s^2 t + q8 s^3 t = 0     (s, t as in knf.py),
giving x = -(q1 + ... + q8 s^3 t)/q0 in K. Each recognized value is checked against the numerical one to
the working precision minus 50 digits. Entries below 10^-(dps-30) in absolute value are taken as 0.
Output (exact tableau file): lines "a i j" or "b i" (1-based) followed by the 8 rational coordinates p/q on the
basis 1, s, s^2, s^3, t, s t, s^2 t, s^3 t; zero entries omitted. This is only a candidate: the proof is the exact
check of all order conditions in verify_exact.py, which does not use any of the numerics here.
Usage: python recognize.py HIGHPREC_POINT OUT [--dps 1500] [--maxdigits 140]
"""
import argparse
import sys
from fractions import Fraction

import mpmath as mp

S = 19
M = S * (S - 1) // 2
IL = [(i, j) for i in range(S) for j in range(i)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("out")
    ap.add_argument("--dps", type=int, default=1500)
    ap.add_argument("--maxdigits", type=int, default=140)
    ap.add_argument("--maxfail", type=int, default=10 ** 6, help="stop after this many failures")
    args = ap.parse_args()
    mp.mp.dps = args.dps
    vals = [mp.mpf(l.split()[0]) for l in open(args.point) if l.strip() and not l.startswith("#")]
    assert len(vals) == M + S
    s = mp.sqrt((15 + 2 * mp.sqrt(15)) / 33)
    t = mp.sqrt((15 - 2 * mp.sqrt(15)) / 33)
    basis = [mp.mpf(1), s, s ** 2, s ** 3, t, s * t, s ** 2 * t, s ** 3 * t]
    zero_tol = mp.mpf(10) ** (-(args.dps - 30))
    out, nfail, hmax = [], 0, 0
    for k, v in enumerate(vals):
        lab = f"b {k - M + 1}" if k >= M else f"a {IL[k][0] + 1} {IL[k][1] + 1}"
        if abs(v) < zero_tol:
            continue
        rel = mp.pslq([v] + basis, maxcoeff=10 ** args.maxdigits, maxsteps=10 ** 7)
        if rel is None or rel[0] == 0:
            print(f"{lab}: no relation", flush=True)
            nfail += 1
            if nfail >= args.maxfail:
                break
            continue
        q = [Fraction(-int(r), int(rel[0])) for r in rel[1:]]
        approx = sum(mp.mpf(c.numerator) / c.denominator * bv for c, bv in zip(q, basis))
        err = abs(approx - v)
        assert err < mp.mpf(10) ** (-(args.dps - 50)) * max(1, abs(v)), (lab, err)
        h = max(max(len(str(abs(c.numerator))), len(str(c.denominator))) for c in q)
        hmax = max(hmax, h)
        out.append(lab + " " + " ".join(str(c) for c in q))
        print(f"{lab}: in K, height {h} digits, check {mp.nstr(err, 3)}", flush=True)
    with open(args.out, "w") as f:
        f.write(f"# exact candidate tableau over K = Q(s, t) (knf.py), from {args.point}; {len(out)} nonzero entries;"
                f" basis 1 s s^2 s^3 t st s^2t s^3t\n")
        f.write("\n".join(out) + "\n")
    print(f"recognized {len(out)} entries, failures {nfail}, max height {hmax} digits", flush=True)


if __name__ == "__main__":
    main()
