"""Claim 1 (IIb/IIb): recompute the positive Newton contributions from the round-ten log and
identify them with the round-seven and round-eight tables.

Reads (as data only): cgpt/order14-24/bb/round10/checks.log.  Runs no ChatGPT code.
The two reference tables below are transcribed by hand from cgpt/order14-24/bb/round7/README.md
("Four groups at infinite scale", "A second scaling", "The indeterminate opening") and
cgpt/order14-24/bb/round8/README.md ("Local results"); they are [Q].
"""
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
LOG = ROOT / "cgpt/order14-24/bb/round10/checks.log"

BASE = {"zero": "0", "zeroX": "0", "z1": "0?", "z2": "0?", "z3": "0?", "one": "1", "oneX": "1",
        "two": "2", "twoX": "2", "inf": "inf", "infX": "inf", "q": "q", "b": "3/2", "bX": "3/2",
        "g": "5/3", "p35": "p35", "p36": "p36", "p45": "p45", "p46": "p46", "v": "v", "z": "z"}


def parse():
    rows = []
    for ln, line in enumerate(LOG.read_text().splitlines(), 1):
        if " vals " not in line or " tau " not in line:
            continue
        w = line.split()
        chart, idx, m, e = w[0], int(w[1]), int(w[2]), int(w[3])
        o = w[w.index("ord") + 2].split(",")
        vD, vT, vc = map(int, o)
        tau = int(w[w.index("tau") + 1])
        cnt = int(w[w.index("count") + 1])
        assert cnt == m * tau, (ln, line)          # count = (number of geometric branches) * v(tau)
        num, mod, pair = (int(w[w.index(x) + 1]) for x in ("num", "mod", "pair"))
        assert tau == num - 4 * pair, (ln, line)   # v(tau) = v(N) - 4 v(det H), N = (det H)^4 tau
        if cnt > 0:
            assert num < mod, (ln, line)           # numerator order visible below the recorded precision
        rows.append(dict(ln=ln, chart=chart, idx=idx, m=m, e=e, vD=vD, vT=vT, vc=vc, tau=tau, cnt=cnt))
    return rows


# round 8 "Local results" (q rows are per root; total branches = 2 * per-root number)
R8 = [  # base, e, (vD,vT,vc), branches(total), vtau
    ("2", 3, (3, 5, -3), 1, 4), ("2", 2, (3, 2, -2), 2, 2), ("2", 3, (0, 4, -1), 1, 1),
    ("1", 1, (0, 0, 2), 2, 4), ("1", 2, (-3, 0, 3), 2, 6), ("1", 4, (0, 0, 6), 2, 22),
    ("1", 1, (0, 0, 1), 8, 3), ("1", 1, (0, 0, 1), 8, 2),
    ("inf", 3, (0, 0, 1), 8, 2), ("inf", 6, (0, 0, 1), 6, 2), ("inf", 2, (0, 0, 2), 2, 4),
    ("0", 6, (6, 6, -5), 6, 2), ("0", 3, (0, 3, -2), 4, 2), ("0", 3, (3, 2, -2), 2, 2),
    ("0", 5, (3, 5, -3), 1, 4), ("0", 2, (2, 2, -1), 12, 2), ("0", 2, (2, 2, -1), 12, 2),
    ("q", 2, (0, 0, 2), 4, 4), ("q", 2, (0, 0, 2), 4, 6), ("q", 2, (0, 0, 2), 4, 5), ("q", 2, (0, 0, 2), 6, 4),
]
R8_ORIGIN = ("0", 3, (3, 3, -2), 32, 2)   # degree-16 X/k group, not a Newton group of round 10

# round 7, infinite scale: (base, e, v(c), branches, vtau); D,T orders are not tabulated there.
R7 = [("p35", 5, -2, 2, 1), ("p45", 5, -2, 3, 2), ("p46", 3, -1, 4, 4), ("p36", 3, -1, 2, 4),
      ("3/2", 2, -1, 12, 2), ("5/3", 2, -1, 12, 2), ("3/2", 3, -1, 2, 4)]


def main():
    rows = parse()
    keys = Counter((r["chart"], r["idx"]) for r in rows)
    dup = [k for k, v in keys.items() if v > 1]
    print("Newton lines parsed:", len(rows), "duplicate (chart,index):", dup)
    assert not dup
    pos = [r for r in rows if r["cnt"] > 0]
    neg = [r for r in rows if r["cnt"] < 0]
    print("lines with positive count:", len(pos), "sum", sum(r["cnt"] for r in pos))
    print("lines with negative count:", len(neg), "sum", sum(r["cnt"] for r in neg))
    # every positive-order zero must have v(c) != 0 (scale zero or pole: inadmissible)
    bad = [r for r in pos if r["vc"] == 0]
    print("positive-count lines with v(c) = 0:", bad)
    assert not bad
    # also: no line with tau > 0 and count 0
    assert all((r["tau"] > 0) == (r["cnt"] > 0) for r in rows)

    # identify with round 8 (all but origin) and round 7 (infinite scale)
    r8 = Counter(R8)
    r7 = Counter(R7)
    left = []
    for r in pos:
        b = BASE[r["chart"]]
        k8 = (b, r["e"], (r["vD"], r["vT"], r["vc"]), r["m"], r["tau"])
        k7 = (b, r["e"], r["vc"], r["m"], r["tau"])
        if r8[k8] > 0:
            r8[k8] -= 1; r["src"] = "round8"
        elif r7[k7] > 0:
            r7[k7] -= 1; r["src"] = "round7"
        else:
            left.append(r); r["src"] = "?"
        print(f"  {r['chart']:5s} {r['idx']:2d} m={r['m']:2d} e={r['e']} (vD,vT,vc)=({r['vD']},{r['vT']},{r['vc']})"
              f" vtau={r['tau']:2d} count={r['cnt']:3d}  -> {r['src']}")
    print("unmatched Newton lines:", left)
    print("round-8 rows not found:", [k for k, v in r8.items() if v], " round-7 rows not found:", [k for k, v in r7.items() if v])
    assert not left and not any(r8.values()) and not any(r7.values())
    s8 = sum(r["cnt"] for r in pos if r["src"] == "round8")
    s7 = sum(r["cnt"] for r in pos if r["src"] == "round7")
    print("round-8 part:", s8, " round-7 part:", s7, " total:", s7 + s8)
    assert (s7, s8) == (88, 309)
    # round-8 tables: total and origin
    tot8 = sum(b * t for (_, _, _, b, t) in R8) + R8_ORIGIN[3] * R8_ORIGIN[4]
    print("round-8 table total incl. origin:", tot8)
    assert tot8 == 373

    # scale signs: zero scale v(c) > 0, infinite scale v(c) < 0
    zs = sum(r["cnt"] for r in pos if r["vc"] > 0)
    inf = sum(r["cnt"] for r in pos if r["vc"] < 0)
    r7zero = 220 + 160 + 24 + 6 + 9 + 48     # round-7 scale-zero table (419) + n1=n2=0 group (48)
    origin = R8_ORIGIN[3] * R8_ORIGIN[4]     # 64, v(c) = -2
    print("Newton positive, zero scale:", zs, " infinite scale:", inf)
    print("zero-scale total 467 +", zs, "=", r7zero + zs, "; infinite-scale total", inf, "+ 64 =", inf + origin)
    assert (r7zero + zs, inf + origin) == (691, 237)
    print("grouping A (new):  13829 + (419+48) + 64 + 397 =", 13829 + 419 + 48 + 64 + s7 + s8)
    print("grouping B (README table): 13829 + 691 + 237 =", 13829 + 691 + 237)
    print("grouping C (round 10): 13829 + 555 + 373 =", 13829 + 555 + 373)
    print("upper bound 108 + 3*4883 =", 108 + 3 * 4883)
    assert 13829 + 419 + 48 + 64 + s7 + s8 == 13829 + 691 + 237 == 13829 + 555 + 373 == 108 + 3 * 4883 == 14757

    # Negative control: perturb one count in memory and check the assertion machinery trips.
    r = dict(pos[0]); r["cnt"] += 1
    try:
        assert r["cnt"] == r["m"] * r["tau"]
        print("NEGATIVE CONTROL FAILED"); sys.exit(1)
    except AssertionError:
        print("negative control: perturbed count rejected")
    print("ALL OK")


if __name__ == "__main__":
    main()
