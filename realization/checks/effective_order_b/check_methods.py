"""Checker b: effective order of the method files, with eob.py (mpmath, 60 digits).
Usage: python3 check_methods.py file1 file2 ...
For each file: p and s from the name; 'cat' in the name -> caterpillar (linear-problem)
conditions only.  Prints max |gamma F| at each order 1..p+1, the classical order,
the D(1) defect, c_s, b, and the max difference between the file's beta and the
(unique) beta computed here on orders 2..p-1."""
import os
import re
import sys
import mpmath as mp
import eob

mp.mp.dps = 60
TOL = mp.mpf(10) ** -40

for path in sys.argv[1:]:
    name = os.path.basename(path)
    m = re.match(r's(\d+)_p(\d+)_', name)
    s, p = int(m.group(1)), int(m.group(2))
    cat = 'cat' in name
    A, b, betaf = eob.read_method(path, 60)
    assert len(b) == s
    alpha = eob.rk_char(A, b, p + 1)
    beta, res = eob.eff_residuals(alpha, p + 1, cat)
    per = []
    for n in range(1, p + 2):
        per.append(max(abs(v * eob.gamma(t)) for (t, v) in res[n]))
    upto_p = max(per[:p])
    at_p1 = per[p]
    # classical order (all trees, or caterpillars only)
    e = eob.exact(p + 1)
    corder = 0
    for n in range(1, p + 2):
        ts = [t for t in eob.trees_of_order(n) if (not cat or eob.is_caterpillar(t))]
        if max(abs(alpha[t] - e[t]) * eob.gamma(t) for t in ts) < TOL:
            corder = n
        else:
            break
    c = [mp.fsum(row) for row in A]
    d = [mp.fsum(b[i] * A[i][j] for i in range(s)) + b[j] * c[j] - b[j] for j in range(s)]
    dmax = max(abs(x) for x in d)
    # compare beta from the file
    bdiff = mp.mpf(0)
    nb = 0
    for key, val in betaf.items():
        t = eob.parse_tree(key)
        n = eob.order(t)
        if 2 <= n <= p - 1:
            bdiff = max(bdiff, abs(val - beta[t]))
            nb += 1
    maxcoef = max([abs(x) for row in A for x in row] + [abs(x) for x in b])
    verdict = "OK" if (upto_p < mp.mpf(10) ** -35 and at_p1 > mp.mpf(10) ** -8) else "FAIL"
    print("%-40s p=%d s=%d %s | max|gF| ord<=p: %s | ord p+1: %s | class.ord %d | D1 %s | c_s-1 %s | max coef %s | beta diff %s (%d) | %s"
          % (name, p, s, 'cat ' if cat else 'full', mp.nstr(upto_p, 3), mp.nstr(at_p1, 3), corder,
             mp.nstr(dmax, 3), mp.nstr(c[-1] - 1, 3), mp.nstr(maxcoef, 4), mp.nstr(bdiff, 3), nb, verdict),
          flush=True)
