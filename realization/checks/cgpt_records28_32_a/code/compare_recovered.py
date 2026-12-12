"""[N] Compares ChatGPT's recovered order-32 inputs (recover32.py output in the kept work folder) with the search's own data
files (not in the repository; workstation folder of the diag32 agent). usage: python3 compare_recovered.py KEEPDIR SEARCHDATA"""
import json, sys
from mpmath import mp, mpf
mp.dps = 160
K, S = sys.argv[1], sys.argv[2]
a = json.load(open(S+'/k15_s39_1.json')); b = json.load(open(K+'/k15_recovered.json'))
print('predictor: K q w', a['K'], a['q'], a['w'], '|', b['K'], b['q'], b['w'], '; orders equal', [s[0] for s in a['stages']] == [s[0] for s in b['stages']])
print('  max node difference %.2e' % max(abs(mpf(x[1])-mpf(y[1])) for x, y in zip(a['stages'], b['stages'])),
      '; max mark difference (6 marks) %.2e' % max(abs(mpf(x)-mpf(y)) for x, y in zip(a['marks'], b['marks'])))
for t in ['Z32s_120', 'Z32s_231']:
    a = json.load(open(S+'/%s.json' % t)); b = json.load(open(K+'/%s.json' % t))
    print(t, ': op K e I', [a[k] for k in ('op', 'K', 'e', 'I')], [b[k] for k in ('op', 'K', 'e', 'I')], '; orders equal', [s[0] for s in a['stages']] == [s[0] for s in b['stages']])
    print('  d %.2e, marks %.2e, chain nodes %.2e, stage nodes %.2e' % (abs(mpf(a['d'])-mpf(b['d'])), max(abs(mpf(x)-mpf(y)) for x, y in zip(a['marks'], b['marks'])),
          max(abs(mpf(x)-mpf(y)) for x, y in zip(a['x'], b['x'])), max(abs(mpf(x[1])-mpf(y[1])) for x, y in zip(a['stages'], b['stages']))))
