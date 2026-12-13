"""Own parser for expanded integer polynomials in the variables Y, c, b (and X, kc, h if present).
Returns dict: exponent tuple -> int.  Fails on anything unexpected (parentheses, '/', unknown names)."""
import re
VARS_DEFAULT = ("Y", "c", "b")

def parse(s, vars=VARS_DEFAULT):
    s = s.replace(" ", "").replace("\n", "")
    assert "(" not in s and ")" not in s and "/" not in s, "unexpected character"
    idx = {v: i for i, v in enumerate(vars)}
    out = {}
    # split into signed terms
    terms = re.findall(r"[+-]?[^+-]+", s)
    assert "".join(terms) == s
    for t in terms:
        sign = 1
        if t[0] in "+-":
            sign = -1 if t[0] == "-" else 1
            t = t[1:]
        coef = 1
        e = [0] * len(vars)
        for f in t.split("*"):
            if f.isdigit():
                coef *= int(f)
            else:
                if "^" in f:
                    v, k = f.split("^")
                    k = int(k)
                else:
                    v, k = f, 1
                if v not in idx:
                    raise ValueError("unknown variable %r" % v)
                e[idx[v]] += k
        key = tuple(e)
        out[key] = out.get(key, 0) + sign * coef
        if out[key] == 0:
            del out[key]
    return out

def read_named(path, vars=VARS_DEFAULT):
    """b1_polys.txt layout: 'NAME poly' per line."""
    d = {}
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        name, p = line.split(None, 1)
        try:
            d[name] = parse(p, vars)
        except ValueError:
            d[name] = None
    return d
