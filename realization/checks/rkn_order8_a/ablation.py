"""Check A: which ingredients does Lemma 6' (dh_1 = 0 at (p, n) = (8, 7)) need?  Reruns enum_dims.allowed with
Lemma 3(c) and/or 3(d) switched off and counts the vectors with dh_1 = 1.  Also sanity checks: (8, 6) and (7, 5) must
give no vectors (Theorem 2), (8, 8) must give some.  Usage: python3 ablation.py"""
import enum_dims as E

orig = E.allowed


def allowed_variant(p, n, start, end, K, use3c=True, use3d=True):
    # same as enum_dims.allowed, with the e_n / e_1 improvements optionally removed
    res = []
    cols = [d for d in E.col_seqs(p, n, K, start) if all(E.dimE(l, d, p, start) <= n for l in range(K + 1))]
    rows = [h for h in E.row_seqs(p, n, K, end) if all(E.dimE(k, h, p, end) <= n for k in range(K + 1))]
    for d in cols:
        for h in rows:
            ok = True
            for l in range(K + 1):
                for k in range(K + 1 - 0):
                    if k + l > p - 1:
                        continue
                    en = 1 if (use3c and end and (2 * l <= p - 2 or (2 * l == p - 1 and start))) else 0
                    e1 = 1 if (use3d and start and (2 * k <= p - 2 or (2 * k == p - 1 and end))) else 0
                    if E.dimE(l, d, p, start) + en + h[k] > n or d[l] + E.dimE(k, h, p, end) + e1 > n:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                res.append((d, h))
    return res


for (u3c, u3d) in [(True, True), (False, True), (True, False), (False, False)]:
    line = []
    for start in (False, True):
        for end in (False, True):
            r = allowed_variant(8, 7, start, end, 7, u3c, u3d)
            line.append(f'S{int(start)}E{int(end)}: {len(r)} vectors, {sum(1 for v in r if v[1][1] == 1)} with dh_1 = 1')
    print(f'(8,7) Lemma 3(c) {"on " if u3c else "off"}, 3(d) {"on " if u3d else "off"}: ' + '; '.join(line))
# consistency with enum_dims.allowed
for start in (False, True):
    for end in (False, True):
        assert set(allowed_variant(8, 7, start, end, 7)) == set(orig(8, 7, start, end, 7))
for p, n in [(8, 6), (7, 5), (6, 4), (8, 8)]:
    tot = sum(len(orig(p, n, s, e, p - 1)) for s in (False, True) for e in (False, True))
    print(f'({p},{n}): {tot} vectors in all four branches' + ('  (Theorem 2: must be 0)' if n < p - 1 else ''))

# Lemma 3(a), (b) (uniqueness at 2l = p under START / END) switched off as well
_dimE = E.dimE
E.dimE = lambda l, d, p, start: _dimE(l, d, p, False)
for (u3c, u3d) in [(True, True), (False, False)]:
    line = []
    for start in (False, True):
        for end in (False, True):
            r = allowed_variant(8, 7, start, end, 7, u3c, u3d)
            line.append(f'S{int(start)}E{int(end)}: {len(r)} vectors, {sum(1 for v in r if v[1][1] == 1)} with dh_1 = 1')
    print(f'(8,7) Lemma 3(a),(b) off, 3(c),(d) {"on " if u3c else "off"}: ' + '; '.join(line))
E.dimE = _dimE
