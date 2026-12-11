import json,collections,glob,sys
c=collections.Counter()
for fn in sys.argv[1:]:
  for l in open(fn):
    if l.startswith('{'):
        r=json.loads(l)
        for s in r['recs']: c[(r['b'],r['x'],s['n'],s['xp'],s['b2'],s['kill_n'],s['local_ok'])]+=1
print('key = (b, x, n, xp, b2, W(n) killable, n <= 2(b-b2))')
for k,v in sorted(c.items()):
    if not k[-1] or k[0]==3: print(k,v)
