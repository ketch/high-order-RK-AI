"""Combine disjoint exact divisor charges over the specified opening fibres."""
from pathlib import Path
import subprocess
import sys


def rows(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith(('[X] rational opening base ', '[X] algebraic opening base ')):
            continue
        words = line.split()
        assert 'additional boundary degree' in line
        key = words[1], words[4]
        if key in values:
            assert "disjoint supplement" in line
        values[key] = values.get(key, 0) + int(words[-1])
    return values


def append_case(report, script, args, marker, base, degree, expected, kind="algebraic", supplement=False):
    result = subprocess.run(
        [sys.executable, 'end_checks/limited.py', '100', sys.executable, '-u',
         'last_pair/' + script, *args], check=True, capture_output=True, text=True,
    ).stdout
    entry, = [line for line in result.splitlines() if line.startswith(marker)]
    assert int(entry.split()[-1]) == expected
    tag = 'disjoint supplement ' if supplement else ''
    line = f'[X] {kind} opening base {base} degree {degree} {tag}additional boundary degree {expected}'
    with report.open('a') as stream:
        stream.write(result + line + '\n')
    print(result + line, flush=True)


if __name__ == '__main__':
    # Rebuild a separate report from the unmodified base file on every run.
    source = Path(sys.argv[1])
    report = source.with_suffix('.complete.log')
    report.write_text(source.read_text().rstrip('\n') + '\n')
    append_case(report, 'tangent_rank.py', ['14'], '[X] rank-drop tangent charge', 7, 10, 200)
    append_case(report, 'quadratic_contact.py', [], '[X] quadratic-contact centre', 2, 2, 16)
    for index, group, degree, order, charge in ((8,1,2,7,180),(11,4,3,3,120)):
        append_case(report, 'cluster_orders.py', [str(index), str(report.parent / 'regular-normal'), str(order)],
                    f'[X] cluster charge at fixed factor {index} ', group, degree, charge, supplement=(index==8))
    append_case(report, 'quartic_touch.py', [], '[X] extra discriminant degree at quartic direction',
                '1', 1, 16, kind='rational', supplement=True)
    values = rows(report)
    assert {k for t, k in values if t == 'rational'} == {'0','1','1/2','3/2','5/6','5/3','2','inf'}
    assert {k for t, k in values if t == 'algebraic'} == {'1','2','4','5','7'}
    extra = sum(values.values())
    assert extra == 1261
    print('[P,X] local divisor degrees beyond the coordinate flags', extra,
          'remaining A1 triple bound', 1261 - extra)
