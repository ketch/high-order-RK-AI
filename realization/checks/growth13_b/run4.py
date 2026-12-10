"""run4.py: (i) NOTES Section 3, item 1: N(2,4) with a hypothetical row bound c for two alpha and four beta while X = 0;
(ii) the increment sequence 3,2,5 repeated, against the remark in NOTES Section 1 on the average 3.5."""
from count_b import make, ALL
print('N(2,4) with rows(2,4) <= c:', {c: make(ALL, rows={(2, 4): c})(2, 4) for c in (16, 15, 14, 13)})
seq = [3, 2, 5] * 4
pairs = set(zip(seq, seq[1:])); bad = {(2, 2), (2, 3), (2, 4), (3, 3)}
print('pairs in 3,2,5,3,2,5,...:', sorted(pairs), ' meets an excluded pair (2,2),(2,3),(2,4),(3,3):', bool(pairs & bad), ' average:', sum(seq) / len(seq))
