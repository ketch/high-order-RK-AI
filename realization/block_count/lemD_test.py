"""Test of Lemma D (NOTES.md, Section 2) on stored plays.

Lemma D: an exact block at level k with kappa has q <= kappa + e + sum_c floor(m_c/2), where e = 0 if X = 0 at
the end of the block and e <= 1 otherwise, and m_c = number of new stages of the block with node c.
In particular q <= kappa + e when the new stages of the block have pairwise distinct nodes.
The program stops at the first violation (fail fast). It also counts blocks with q > kappa + e ("excess"),
and blocks containing a repeated node.
"""
import sys
from collections import Counter
import blocks


def main(files):
    nb = nexc = nrep = nrep_exc = 0
    excess_list = []
    for f in files:
        try:
            d, res = blocks.analyze(f)
        except Exception as e:
            print(f"# {f}: SKIPPED ({e})")
            continue
        c = d['_nodes']
        for r in res:
            for b in r['exact']:
                kap, q, e = b['kappa'], b['q'], b['Xend']
                mult = Counter(c[s] for s in b['stages'])
                pairs = sum(m // 2 for m in mult.values())
                bound = min(kap + e + pairs, 2 * (kap + e))
                nb += 1
                if q > bound:
                    raise RuntimeError(f"Lemma D violated: {f} level {r['k']} block {b} nodes {mult}")
                rep = any(m > 1 for m in mult.values())
                nrep += rep
                if q > kap + e:
                    nexc += 1
                    nrep_exc += rep
                    excess_list.append((f.split('/')[-1], r['k'], kap, e, q, pairs))
    print(f"exact blocks: {nb}; with a repeated node among their new stages: {nrep}; "
          f"with q > kappa + e: {nexc} (of these with a repeated node: {nrep_exc})")
    for x in excess_list[:40]:
        print("   excess block (file, k, kappa, e, q, pairs):", x)


if __name__ == '__main__':
    main(sys.argv[1:])
