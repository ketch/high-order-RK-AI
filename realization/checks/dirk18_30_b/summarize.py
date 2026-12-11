"""summarize.py: one line per record of structure.py output (jsonl files given as arguments)."""
import json, sys
for fn in sys.argv[1:]:
    for l in open(fn):
        d = json.loads(l)
        if not d.get('reached14'):
            print(d['P'], d['mode'], 'filter', d['filter'], d['seed'], 'no 14-stage end (deepest stage %s, %s s)' % (d.get('deepest_stage'), d.get('tbuild'))); continue
        st14 = [tuple(a[:2]) for a in d.get('st14_accepted', [])]
        c1 = d.get('chain20', {}); c2 = d.get('chain20_faithful', {})
        print(d['P'], d['mode'], 'filter', d['filter'], d['seed'], 'diag14', d['diag14'], 'actual13,14', d['actual_13_14'], 'U6(10..13)', d.get('dimU6'), d.get('dimU6_13'), 'U7,8,9(12)', d.get('dimU7_12'), d.get('dimU8_12'), d.get('dimU9_12'),
              'U7=Q1', d.get('U7_eq_Q1'), 'U8=Q2', d.get('U8_eq_Q2'), 'model', d.get('model_nodes'), 'model(random v)', d.get('model_nodes_random_v'),
              '| st13 solvable', d.get('st13_solvable'), 'accepted', [tuple(a[:2]) for a in d.get('st13_accepted', [])],
              '| st14', st14, '| reached', c1.get('reached'), c2.get('reached'), 'd(chain)', c1.get('d', {}).get('9'), c2.get('d', {}).get('9'))
