"""Own parser (second check of o14_qi_E, Part 1).  Reads expanded integer polynomials in Y, c, b
(no parentheses, no '/', checked) into dicts {(eY, ec, eb): int}.  Written independently of o14_qi_E."""
import re, os

VARS = ("Y", "c", "b")
TERM = re.compile(r"([+-]?)([^+-]+)")


def parse(s, vars=VARS):
    s = re.sub(r"\s", "", s)
    if "(" in s or ")" in s or "/" in s:
        raise ValueError("parenthesis or '/' in input")
    idx = {v: i for i, v in enumerate(vars)}
    P = {}
    pos = 0
    for m in TERM.finditer(s):
        if m.start() != pos:
            raise ValueError("unparsed text at %d" % pos)
        pos = m.end()
        sign = -1 if m.group(1) == "-" else 1
        coef = sign
        e = [0] * len(vars)
        for f in m.group(2).split("*"):
            if f.isdigit():
                coef *= int(f)
            else:
                if "^" in f:
                    v, k = f.split("^")
                    k = int(k)
                else:
                    v, k = f, 1
                e[idx[v]] += k   # KeyError on unknown variable
        e = tuple(e)
        P[e] = P.get(e, 0) + coef
        if P[e] == 0:
            del P[e]
    if pos != len(s):
        raise ValueError("trailing text")
    return P


def load(folder):
    """W, D, E from b1_polys.txt (lines W, Ds, Es), R1 from R1_Q.txt, lcD from lcD.txt."""
    named = {}
    for line in open(os.path.join(folder, "b1_polys.txt")):
        line = line.strip()
        if line:
            name, rest = line.split(None, 1)
            named[name] = rest
    W = parse(named["W"])
    D = parse(named["Ds"])
    E = parse(named["Es"])
    R1 = parse(open(os.path.join(folder, "R1_Q.txt")).read())
    lcD = parse(open(os.path.join(folder, "lcD.txt")).read())
    return W, D, E, R1, lcD


def deg(P, i):
    return max(e[i] for e in P)


def coeff_in(P, i, k):
    """coefficient of var_i^k, as a dict with that exponent set to 0"""
    out = {}
    for e, c in P.items():
        if e[i] == k:
            f = list(e); f[i] = 0
            out[tuple(f)] = c
    return out
