"""Tables from logs/ (checker B, 147-stage order-36 check). usage: python3 summarize.py > logs/summary.txt
Reads own_*.log / pown_* / claim*_*.log (own_trees.jl), forest_*.log, series*_*.log."""
import glob, os, re

L = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')


def own(name):
    f = os.path.join(L, name + '.log')
    if not os.path.exists(f):
        return None
    ex, rs, excl = {}, {}, []
    for line in open(f):
        m = re.match(r'(EX|RS) order +(\d+) .*?max\|d\| <= (\S+)\s+max radius (\S+)\s+min\|d\| >= (\S+)\s+(?:excl0 (\d+))?', line)
        if m:
            d = ex if m.group(1) == 'EX' else rs
            d[int(m.group(2))] = dict(max=float(m.group(3)), rad=float(m.group(4)), min=float(m.group(5)),
                                      excl=int(m.group(6)) if m.group(6) else None, line=line.rstrip())
        if line.startswith('  excl0 tree'):
            excl.append(line.rstrip())
    done = any(l.startswith('done') for l in open(f))
    return ex, rs, excl, done


def show_own(name, p):
    r = own(name)
    if r is None:
        print(name, ': no log'); return
    ex, rs, excl, done = r
    print('==', name, '(finished)' if done else '(NOT finished)')
    if ex:
        print('  exhaustive orders 1..%d: max|d| %.1e (largest radius %.1e); enclosures excluding 0 at orders <= p: %d'
              % (max(ex), max(v['max'] for v in ex.values()), max(v['rad'] for v in ex.values()),
                 sum(v['excl'] or 0 for k, v in ex.items() if k <= p)))
    if rs:
        low = [v for k, v in rs.items() if k <= p]
        if low: print('  random orders 1..%d: max|d| %.1e (largest radius %.1e); enclosures excluding 0: %d'
              % (p, max(v['max'] for v in low), max(v['rad'] for v in low), sum(v['excl'] or 0 for v in low)))
        for k in sorted(rs):
            v = rs[k]
            print('   ', v['line'])
    print('  order-%d trees with enclosure excluding 0 (SHOWEXCL): %d listed' % (p + 1, len(excl)))
    for e in excl[:5]:
        print('   ', e[:160])


def show_text(pattern):
    for f in sorted(glob.glob(os.path.join(L, pattern))):
        print('==', os.path.basename(f))
        for line in open(f):
            print('  ', line.rstrip()[:400])


for n in ['own_rk4']:
    show_own(n, 4)
for n in ['own_s147', 'own_c148', 'pown_s147', 'claimE100_s147', 'claimE100all_s147', 'claimE65_s147', 'claimyE100_s147']:
    show_own(n, 36)
show_text('forest_*.log'); show_text('pforest_*.log'); show_text('series*.log'); show_text('pseries*.log')
