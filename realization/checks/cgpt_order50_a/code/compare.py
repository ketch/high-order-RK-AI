"""Compare the exact tableau (exact.pkl from build.py) with the decimal file, and write the exact
tableau as 'a i j p/q' / 'b i p/q' lines (one-based, nonzero entries only).

Usage: python3 compare.py EXACT_PKL DECIMAL_FILE OUT_TXT
"""
import pickle
import re
import sys

from flint import fmpq as Q, fmpz

NUM = re.compile(r'^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$')


def parse_decimal(s):
    m = NUM.match(s)
    assert m and (m.group(2) or m.group(3)), s
    sign, ip, fp, ex = m.group(1), m.group(2) or "", m.group(3) or "", int(m.group(4) or 0)
    num = int(ip + fp or "0")
    e = ex - len(fp)
    q = Q(num * 10 ** e) if e >= 0 else Q(num, 10 ** (-e))
    return -q if sign == "-" else q


def main(pkl, dec, out):
    data = pickle.load(open(pkl, "rb"))
    A = [[Q(t) for t in r] for r in data["A"]]
    b = [Q(t) for t in data["b"]]
    s = len(A)
    assert s == 266 and len(b) == s
    seen = set()
    tol = Q(1, 10 ** 400)
    worst_scaled = Q(0)
    worst_rel = Q(0)
    nonzero_exact = 0
    count = 0
    for line in open(dec):
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        if p[0] == "a":
            i, j, v = int(p[1]), int(p[2]), p[3]
            assert 1 <= j < i <= s
            x = A[i - 1][j - 1]
        else:
            assert p[0] == "b" and len(p) == 3
            i, j, v = int(p[1]), None, p[2]
            x = b[i - 1]
        key = (p[0], i, j)
        assert key not in seen
        seen.add(key)
        d = parse_decimal(v)
        err = abs(x - d)
        scale = max(Q(1), abs(d))
        if err / scale > worst_scaled:
            worst_scaled = err / scale
        if x != 0:
            nonzero_exact += 1
            if err / abs(x) > worst_rel:
                worst_rel = err / abs(x)
        else:
            assert d == 0, key
        assert err < tol * scale, (key, float(err))
        count += 1
    assert count == s * (s - 1) // 2 + s == len(seen)
    def lg(q):
        if q == 0:
            return "-inf (exact)"
        n, dd = int(q.numerator), int(q.denominator)
        return "%.2f" % ((len(str(n)) - len(str(dd))))
    print("compared", count, "coefficients (every a_ij, i>j, and every b_i)")
    print("max |exact - decimal| / max(1,|decimal|): about 10^", lg(worst_scaled))
    print("max |exact - decimal| / |exact| over nonzero exact entries: about 10^", lg(worst_rel))
    print("all within 1e-400 * max(1,|decimal|): True")
    print("nonzero exact entries:", nonzero_exact)
    with open(out, "w") as fh:
        fh.write("# 266-stage explicit RK method, exact rational coefficients rebuilt by check A of cgpt/order50\n")
        fh.write("# (realization/checks/cgpt_order50_a/code/build.py); one-based; entries not listed are zero\n")
        for i in range(s):
            for j in range(i):
                if A[i][j] != 0:
                    fh.write("a %d %d %s\n" % (i + 1, j + 1, str(A[i][j])))
        for i in range(s):
            if b[i] != 0:
                fh.write("b %d %s\n" % (i + 1, str(b[i])))


if __name__ == "__main__":
    main(*sys.argv[1:4])
