#!/usr/bin/env python3
"""Row scalings of a stored tableau (check A, own code).

For every stage i: ||a_i||_1 = sum_j |a_ij|, max_j |a_ij|, c_i, and the cancellation in forming the stage on smooth
data: rho_i = max over k = 0..KMAX of sum_j |a_ij| |c_j|^k / |sum_j a_ij c_j^k| (about the factor by which rounding
errors in the earlier stages are amplified in stage i; log10 rho_i = decimal digits lost). Evaluated in Arb at 1400 bits
on the exact rational values of the stored decimals. Optionally reads the stage-order table of a chk33.py log.

Usage: rows33.py FILE [--log CHK33_LOG] [--first 68] [--kmax 16]
"""
import argparse, math, re
from flint import arb, ctx
import chk33 as C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('file')
    ap.add_argument('--log', default=None)
    ap.add_argument('--first', type=int, default=68)
    ap.add_argument('--kmax', type=int, default=16)
    args = ap.parse_args()
    ctx.prec = 1400
    s, a, b, upper = C.read_tableau(args.file)
    A, B = C.to_fraction_tableau(s, a, b)
    Aa = [[C.arb_of(x) for x in row] for row in A]
    c = [sum(row, arb(0)) for row in Aa]
    q = {}
    if args.log:
        for line in open(args.log):
            m = re.match(r'\s+(\d+)\s+([+-]\d\.\d+)\s+([+-]\d\.\d+e[+-]\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)', line)
            if m:
                q[int(m.group(1))] = (int(m.group(5)), int(m.group(6)), float(m.group(7)), float(m.group(8)))
    L10 = math.log(10)
    rows = []
    for i in range(s):
        n1 = sum((abs(x) for x in Aa[i]), arb(0))
        mx = max([abs(float(x.mid())) for x in Aa[i]] + [0.0])
        rho = 0.0
        if i > 0:
            for k in range(args.kmax + 1):
                S = sum((Aa[i][j] * c[j] ** k for j in range(i)), arb(0))
                Sa = sum((abs(Aa[i][j]) * abs(c[j]) ** k for j in range(i)), arb(0))
                if S != 0 and Sa > 0:
                    r = float((Sa / abs(S)).log().mid()) / L10
                    rho = max(rho, r)
        rho0 = float((n1 / abs(c[i])).log().mid()) / L10 if (i > 0 and c[i] != 0) else 0.0
        rows.append((i + 1, float(c[i].mid()), float(B[i]), float(n1.mid()), mx, rho0, rho))
    hdr = '  stage   c_i       b_i         ||a_i||_1   max|a_ij|   log10(||a_i||_1/|c_i|)  log10 rho_i' + ('   q(1e-60) q(1e-30)  max def n<=q  def at q+1' if q else '')
    print('== %s: s = %d; first part = stages 1..%d' % (args.file, s, args.first))
    for part, rng in (('first part', range(0, args.first)), ('rest', range(args.first, s))):
        sel = [rows[i] for i in rng]
        print('-- %s: largest log10 rho %.1f (stage %d); largest ||a_i||_1 %.2e (stage %d); largest |a_ij| %.2e'
              % (part, max(r[6] for r in sel), max(sel, key=lambda r: r[6])[0], max(r[3] for r in sel),
                 max(sel, key=lambda r: r[3])[0], max(r[4] for r in sel)))
    print(hdr)
    for r in rows:
        extra = ''
        if r[0] in q:
            extra = '   %3d      %3d       %.1e      %.1e' % q[r[0]]
        print('  %4d  %+.4f  %+.3e  %.3e   %.3e   %5.1f                   %5.1f%s' % (r + (extra,)))


if __name__ == '__main__':
    main()
