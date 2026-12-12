"""Write the tree table of dirk_eval.tree_table(p) for ns_dirk.jl: one line per tree, 'left right gamma' (0-based ids,
tree 0 = single node with left = right = -1)."""
import sys
from dirk_eval import tree_table
p, out = int(sys.argv[1]), sys.argv[2]
order, gamma, left, right, kids = tree_table(p)
with open(out, 'w') as f:
    for k in range(len(order)):
        f.write('%d %d %d\n' % (left[k], right[k], int(gamma[k])))
