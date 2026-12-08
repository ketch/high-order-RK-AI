"""python3 summ6.py NAME: largest defects through the order and at the next order, from logs/series_NAME.log and logs/forest_NAME.log"""
import sys, os
d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'logs')
for t in ('forest', 'series'):
    for l in open('%s/%s_%s.log' % (d, t, sys.argv[1])):
        if 'relative defects at orders' in l: v = [float(x) for x in l.split(':')[1].split()]; print(t, "orders 1..%d: largest %.1e;" % (len(v)-1, max(v[:-1])), "order %d: %.1e" % (len(v), v[-1]))
        elif l.startswith('stages'): print(l.strip())
