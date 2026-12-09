"""count3.py: the list of cases of NOTES.md, Section 7: largest k with growth 2, 2 at an end of type O, from the statements of the lemmas.
T[h]: largest x at a state with b = 2, no a-stage later, at most h b-stages left (Lemmas 3, 4; T[2] <= 3+1+T[1]).
ROWS[a,b]: largest number of rows with X = 0, a a-stages and b b-stages used (Lemma 5 and [L2], Lemma 5; Lemma 6)."""
T = {0: 3, 1: 5}; T[2] = 3+1+T[1]
ROWS = {(1, 0): 1, (2, 0): 2, (1, 1): 4, (2, 1): 5, (1, 2): 5, (2, 2): 8}
def b1(na, h):
    """largest x at a state with b = 1, X != 0: na a-stages and h b-stages left.  At most one new stage (two if the second one kills everything)"""
    best = 2
    if na:
        for used in range(h+1):                       # b-stages used before the next a-stage
            best = max(best, 1+(1+T[h-used] if na == 1 else 1+b2(na-1, h-used)), 1+b1(na-1, h-used))
    return best
def b2(na, h): return T[h] if na == 0 else None
out = []
for (a, b), r in ROWS.items():
    out.append((r, 'a %d, b %d used, %d rows, no row acts as 0' % (a, b, r)))
    if a == 2:
        # s_X is down (b = 2 afterwards): a c-stage, or a b-stage if one is left.  The first stage of order > k is a b-stage.
        if b: x = T[2-b]; x -= (a, b) == (2, 2); out.append((r+x, 'a 2, b %d, %d rows; down c-stage; then %d%s' % (b, r, x, ' (8 rows and x = 3 excluded: Section 6)' if b == 2 else '')))
        if b < 2: out.append((r+T[1-b], 'a 2, b %d, %d rows; down b-stage; then %d' % (b, r, T[1-b])))
    else:
        out.append((r+T[2-b], 'a 1, b %d, %d rows; old a-stage; then %d' % (b, r, T[2-b])) if (a, b) != (1, 2) else (max(4+T[0], 5+1), 'a 1, b 2; old a-stage (five rows: W = t^2 P_m, x <= 1)'))
        if b:
            rr = 3 if b == 1 else r                   # four rows with one b-stage contain f -> f(xi), xi != 0, which does not kill t^d P_m
            out.append((rr+b1(1, 2-b), 'a 1, b %d, %d rows; down c-stage, b = 1; then %d' % (b, rr, b1(1, 2-b))))
        if b < 2: out.append((r+b1(1, 1-b), 'a 1, b %d, %d rows; down b-stage, b = 1; then %d' % (b, r, b1(1, 1-b))))
out.append((max([1+T[2], 1+1+T[1], 1+1+T[0], 2+1]), 'no a-stage; old a-stage, b = 1; then a-stage'))
for k, s in sorted(out, reverse=True): print('%3d  %s' % (k, s))
print('T =', T, ' largest k:', max(out)[0])
