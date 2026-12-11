"""Fill the tables of CHECK.md from the logs (prints Markdown rows)."""
import json
import re
import sys
import glob
import os


def graph_table():
    for line in open('logs/methods_graph.jsonl'):
        d = json.loads(line)
        if 'claim' not in d:
            continue
        ws = ', '.join('%d (%s)' % (W, 'b' if st == 'bounds' else 'ilp') for D, W, st in d['W'])
        ok = all(d['claim_ok'].values())
        print('| `%s` | %d | %d | %s | %s | %s | %d / %d / %d / %d |' % (
            d['name'], d['s'], d['depth'], ' '.join(map(str, d['level_profile'])), ws,
            'agrees' if ok else 'DIFFERS %s' % d['claim_ok'], len(d['dead']), len(d['empty_rows']),
            len(d['duplicate_rows']), d['dj_classes']))


def survey_table():
    for line in open('logs/survey_b.jsonl'):
        d = json.loads(line)
        m = d['mine']
        dt = d['depth_by_tol']
        h = d['small_entries_log10_hist']
        if h:
            ex = sorted(e for e, _ in h)
            rng = '%d entries, 1e%d..1e%d%s' % (sum(c for _, c in h), ex[-1], ex[1] if ex[0] == -999 else ex[0],
                                                ' (+%d below 1e-308)' % dict(h)[-999] if -999 in dict(h) else '')
        else:
            rng = 'none'
        print('| %d | %d | %d / %d | %d | %d, %d, %d, %d | %d | %s | %s |' % (
            d['p'], m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8],
            ', '.join(str(dt[k][0]) for k in ['1e-80', '1e-60', '1e-40', '1e-20', '1e-10']), rng))


def results_table():
    names = ['s23_p10_d11', 's30_p12_d14', 's32_p12_d12', 's37_p13_d13', 's41_p14_d14', 's51_p15_d15',
             's57_p16_d16', 's65_p17_d17', 's71_p18_d18', 's83_p19_d19', 's92_p20_d20']
    for n in names:
        logs = sorted(glob.glob('logs/crt_%s*.log' % n)) or sorted(glob.glob('logs/mod_%s.log' % n))
        if not logs:
            print('| `%s` | (missing) |' % n)
            continue
        txt = ''.join(open(f).read() for f in logs)
        p = int(re.search(r'_p(\d+)_', n).group(1))
        bits = re.search(r'bits\(LA\) (\d+) bits\(Lb\) (\d+) .*bits\(Nmax\) (\d+)', txt)
        ntrees = re.search(r'all (\d+) trees through order', txt)
        el = re.findall(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', txt)
        mem = re.findall(r'Maximum resident set size \(kbytes\): (\d+)', txt)
        if 'crt' in logs[0]:
            res = re.findall(r'RESULT.*', txt)
            if 'part' in logs[0]:
                nq = sum(int(x) for x in re.findall(r'hold modulo (\d+) primes \(eligible', txt))
                tb = sum(float(x) for x in re.findall(r'product (\d+) bits >', txt))
                ok = len(res) == 2 and all('RESULT PART' in r for r in res)
                rs = '[X] all hold (2 jobs, %.0f bits)' % tb if ok else 'INCOMPLETE'
            else:
                nq = int(re.search(r'; (\d+) primes, product', txt).group(1)) if 'RESULT [X' in txt else -1
                rs = '[X] all hold' if 'RESULT [X' in txt else 'INCOMPLETE/FAIL'
        else:
            nq = int(re.search(r'modulo (\d+) primes \(largest', txt).group(1))
            rs = '[M] all hold mod %d primes' % nq
        print('| `%s` | %d | %s | %s, %s | %s | %d | %s | %s, %s |' % (
            n, p, ntrees.group(1) if ntrees else '?', bits.group(1), bits.group(2),
            bits.group(3) if 'crt' in logs[0] else '(not used)', nq, rs, ' + '.join(el),
            ' / '.join('%.0f MB' % (int(x) / 1e3) for x in mem)))


if __name__ == '__main__':
    {'graph': graph_table, 'survey': survey_table, 'results': results_table}[sys.argv[1]]()
