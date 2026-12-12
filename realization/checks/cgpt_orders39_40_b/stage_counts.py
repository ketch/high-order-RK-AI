"""Construction counts at orders 39 and 40 from the project code (checker B): a(p, False) of
realization/checks/nonlinear/bounds.py and construction(p) of figures/stage_bounds.py (function source extracted with
ast, so the plotting script is not run). Run from the project root."""
import ast, sys
sys.path.insert(0, 'realization/checks/nonlinear')
import bounds
src = open('figures/stage_bounds.py').read()
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'construction'][0]
ns = {}; exec(ast.get_source_segment(src, fn), ns)
assert [ns['construction'](p) for p in (12, 20, 30, 40, 60, 100)] == [40, 90, 163, 253, 449, 932]
low = dict(map(int, l.split()) for l in open('figures/lower_bounds.txt') if l.strip() and l[0] != '#')
for p in (38, 39, 40):
    print('p', p, 'lower bound', low[p], 'a(p,False)', bounds.a(p, False), 'a(p,True)', bounds.a(p), 'construction(p)', ns['construction'](p))
