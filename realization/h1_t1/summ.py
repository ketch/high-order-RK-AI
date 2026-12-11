import sys,json
for l in sys.stdin:
    r=json.loads(l)
    if 'err' in r: print(r); continue
    print(r['start'],'res %.1e'%r['res'],'sepxi %.1e'%r['sepxi'],'sq',['%.0e'%a for a in r['sq']],'sW',['%.0e'%a for a in r['sW']],'condC %.0e'%r['condC'],'eig',r['eig'])
