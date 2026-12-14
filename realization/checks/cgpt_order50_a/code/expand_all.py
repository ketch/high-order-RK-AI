"""Expand the whole claimed (unit-diagonal) tableau exactly over Q, compare every coefficient exactly with the
decimal file, and write it as 'a i j p/q' / 'b i p/q' lines (one-based, nonzero entries only).

Usage: python3 expand_all.py CHECKPOINT CORRECTION_Z DECIMAL_FILE OUT_TXT CPU[,CPU...]
The coefficient vectors over the 45 basis rows (Y_adj and F rows) are computed in the main process; the
products with the basis rows are done by one worker per listed CPU.
"""
import gc
import os
import pickle
import sys
import time
from math import factorial
from multiprocessing import Pool

from flint import fmpq as Q, fmpq_mat as Mat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ring_assemble import to_unit_diagonal
from compare import parse_decimal

T0 = time.time()
BASIS = None
DEC = None
N1 = None
OUT = None


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


def worker(args):
    cpu, jobs = args
    os.sched_setaffinity(0, {cpu})
    tol = Q(1, 10 ** 400)
    path = "%s.part%d" % (OUT, cpu)
    worst = Q(0)
    with open(path, "w") as fh:
        for key, coef, tail in jobs:
            nz = [(k, Q(c)) for k, c in enumerate(coef) if c != "0"]
            row = [sum((c * BASIS[k][l] for k, c in nz), Q(0)) for l in range(N1)] + [Q(t) for t in tail]
            for j, x in enumerate(row, start=1):
                d = parse_decimal(DEC[(key, j)])
                err = abs(x - d) / max(Q(1), abs(d))
                assert err < tol, (key, j)
                if err > worst:
                    worst = err
                if x != 0:
                    fh.write(("b %d %s\n" % (j, x)) if key == "b" else ("a %d %d %s\n" % (key, j, x)))
            fh.write("#done %s\n" % key)
            fh.flush()
    return path, str(worst)


def main(ckp, hatp, dec, out, cpus):
    global BASIS, DEC, N1, OUT
    ck = to_unit_diagonal(pickle.load(open(ckp, "rb")), pickle.load(open(hatp, "rb")))
    L = lambda v: [Q(t) for t in v]
    n1, n2, E = ck["n1"], ck["n2"], ck["E"]
    N1, OUT = n1, out
    pred_rows = ck["A"]                                   # strings; written out as they are
    BASIS = [L(r) for r in ck["Yb"]] + [L(r) for r in ck["Fb"]]
    pool, X, zc, zt = L(ck["pool"]), L(ck["X"]), L(ck["zc"]), L(ck["zt"])
    Hc = [L(r) for r in ck["Hc"]]
    At = [L(r) for r in ck["At"]]
    D = Q(ck["D"])
    nY, nF = 25, 20
    log("loaded")
    Linv = Mat([[x ** i for i in range(nF)] for x in pool]).inv()
    Wint = (Mat([[Q(factorial(k) * factorial(j), factorial(k + j + 2)) for j in range(nF)]
                 for k in range(E + 1)]) * Linv).tolist()
    Lint = (Mat([[Q(1, j + 1) for j in range(nF)]]) * Linv).tolist()[0]
    jr = lambda sp: n2 - 1 - sp
    cG = []
    for sp in range(n2):
        x = X[sp]
        q = [Q(0)] * (nY + nF)
        for i in range(24):
            q[i + 1] += (i + 1) * x ** i
        for m in range(nF):
            q[nY + m] += sum((x ** i * Linv[i, m] for i in range(nF)), Q(0))
        cG.append([-zc[sp] * t for t in q])
    jobs = []
    for sp in range(n2):
        j = jr(sp)
        w = [Q(0)] * nY + [sum((Hc[k][j] / D ** k * Wint[k][m] for k in range(E + 1)), Q(0)) for m in range(nF)]
        corr = []
        for up in range(sp):
            a2 = D * At[jr(up)][j]
            if a2 != 0:
                for t in range(nY + nF):
                    w[t] += a2 * cG[up][t]
            corr.append(a2 * zc[up] / zc[sp])
        u = [t / zc[sp] for t in w]
        for i in range(nY):
            u[i] += X[sp] ** i
        jobs.append((n1 + sp + 1, [str(t) for t in u], [str(t) for t in corr]))
        if sp % 16 == 0:
            log("coefficients of row", n1 + sp + 1)
    b2 = [zt[jr(sp)] for sp in range(n2)]
    cB = [Q(1)] * nY + list(Lint)
    for sp in range(n2):
        for t in range(nY + nF):
            cB[t] += b2[sp] * cG[sp][t]
    jobs.append(("b", [str(t) for t in cB], [str(b2[sp] * zc[sp]) for sp in range(n2)]))
    log("all coefficient vectors done")
    DEC = {}
    for line in open(dec):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "b":
            DEC[("b", int(p[1]))] = p[2]
        elif int(p[1]) > n1:
            DEC[(int(p[1]), int(p[2]))] = p[3]
        else:
            DEC[("pred", int(p[1]), int(p[2]))] = p[3]
    # predictor rows: exact comparison here
    tol = Q(1, 10 ** 400)
    worst = Q(0)
    for i, r in enumerate(pred_rows, start=1):
        for j, s in enumerate(r, start=1):
            x = Q(s)
            d = parse_decimal(DEC.pop(("pred", i, j)))
            err = abs(x - d) / max(Q(1), abs(d))
            assert err < tol, (i, j)
            if err > worst:
                worst = err
    log("predictor rows 1..%d: all entries within 1e-400 of the decimals" % n1)
    del ck, Hc, At
    gc.collect()
    chunks = [(c, []) for c in cpus]
    for n, job in enumerate(sorted(jobs, key=lambda jb: -len(jb[2]))):
        chunks[n % len(cpus)][1].append(job)
    with Pool(len(cpus)) as p:
        res = p.map(worker, chunks, chunksize=1)
    for _, wv in res:
        if Q(wv) > worst:
            worst = Q(wv)
    log("all rows expanded and compared; largest |exact - decimal| / max(1,|decimal|) as a float: %.3e"
        % float(worst) if worst != 0 else "exact = decimal everywhere")
    # assemble the file in order
    parts = {}
    for path, _ in res:
        cur = None
        for line in open(path):
            if line.startswith("#done"):
                k = line.split()[1]
                parts[int(k) if k != "b" else "b"] = cur if cur is not None else []
                cur = None
                continue
            if cur is None:
                cur = []
            cur.append(line)
    with open(out, "w") as fh:
        fh.write("# 266-stage explicit RK method of cgpt/order50, exact rational coefficients rebuilt by check A\n")
        fh.write("# (realization/checks/cgpt_order50_a/code); one-based; entries not listed are zero\n")
        for i, r in enumerate(pred_rows, start=1):
            for j, s in enumerate(r, start=1):
                if s != "0":
                    fh.write("a %d %d %s\n" % (i, j, s))
        for i in range(n1 + 1, n1 + n2 + 1):
            fh.writelines(parts[i])
        fh.writelines(parts["b"])
    for path, _ in res:
        os.remove(path)
    log("written", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], [int(t) for t in sys.argv[5].split(",")])
