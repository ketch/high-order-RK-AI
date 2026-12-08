"""Writes the exact openings used at orders 20 and 23 (authors' opening5.py in a scratch copy, with the arguments of build20.py, build23.py). usage: dump.py COPY OUT20.json OUT23.json"""
import sys, json, re
sys.path.insert(0, sys.argv[1]+'/cgpt/priority-work'); import opening5 as op
t20 = open(sys.argv[1]+'/cgpt/certify-17-20-23/build20.py').read(); t23 = open(sys.argv[1]+'/cgpt/certify-17-20-23/build23.py').read()
a20 = eval(re.search(r'^opening=(.*)$', t20, re.M).group(1)); a23 = eval(re.search(r'S=op\.run(\(.*\))$', t23, re.M).group(1)); print('arguments', a20, a23)
for a, o in ((a20, sys.argv[2]), (a23, sys.argv[3])):
    S = op.run(*a); e = lambda x: [[str(c) for c in op.q(x).a.to_list()[::-1]], [str(c) for c in op.q(x).b.to_list()[::-1]]]
    json.dump(dict(args=repr(a), A=[[e(x) for x in r] for r in S.A], c=[e(x) for x in S.c], z=[e(x) for x in S.z], rows=[[o_, [e(x) for x in g], [e(x) for x in r]] for o_, g, r in S.rows], disc=e(op.E(op.disc))), open(o, 'w'))
