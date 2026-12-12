"""Check A: write the positive-control mutants of ../../tools/spancheck/spancheck.py into this folder (one changed
line each; generated files, not meant to be committed). Use: SPANMOD=mut1_noself python3 compare_random.py q 200 3."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', '..', 'tools', 'spancheck', 'spancheck.py')).read()
pop = ('g, _, kind, i, j = heapq.heappop(heap)', '_, g, kind, i, j = heapq.heappop(heap)')
ch = "ch = [f for f in (h, q) if (peval(f, lo) > 0) != (peval(f, hi) > 0)]"
muts = {
    'mut1_noself': [('for m in range(1, k + 1):', 'for m in range(1, k):')],              # no product with itself
    'mut2_noheapgrade': [('heapq.heappush(heap, (g, cnt, kind, i, j))', 'heapq.heappush(heap, (cnt, g, kind, i, j))'),
                         pop],                                                              # FIFO, not by grade
    'mut3_stateonly': [('piv = next((q for q in range(n) if not isz(v[q])), None)',
                        'piv = next((q for q in range(s) if not isz(v[q])), None)')],      # span test on u(t) only
    'mut4_noprod_pairs': [("push(g + retained[m][0], 'prod', k, m)",
                           "push(g + retained[m][0], 'prod', k, m) if m == k else None")],  # only self-products
    'mut5_wrongroot': [(ch, ch.replace('!=', '=='))],                                       # wrong factor kept
    'mut6_nounitcheck': [("        R.inv_or_split(res)  # a failure must be a unit", "        pass  # mutant")],
}
for name, reps in muts.items():
    out = src
    for a, b in reps:
        assert out.count(a) == 1, (name, a)
        out = out.replace(a, b)
    with open(os.path.join(HERE, name + '.py'), 'x') as f:
        f.write(out)
print('written', ', '.join(muts))
