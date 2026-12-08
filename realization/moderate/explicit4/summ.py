"""python3 summ.py NAME ORDER: largest defects through ORDER and at ORDER+1 in logs/forest_NAME.log and logs/series_NAME.log"""
import sys
for k in ('forest', 'series'):
    for l in open('logs/%s_%s.log' % (k, sys.argv[1])):
        if 'defects at orders' in l: v = [float(x) for x in l.split(':', 1)[1].split()]; p = int(sys.argv[2]); assert len(v) == p+1, len(v); print(k, "through %d: %.1e; at %d: %.1e" % (p, max(v[:p]), p+1, v[p]))
