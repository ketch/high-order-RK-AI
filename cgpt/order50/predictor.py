"""Construct the 124 signed predictor rows. The JSON is a temporary replay witness."""
import json
from pathlib import Path
import sys

from moments import Engine, extend, finish, initial, layer, marks


def build():
    s = Engine(3)
    initial(s, Path(__file__).with_name("dense5.json"))
    for group in [(5, 5, 1), (5, 6, 2), (6, 7, 2), (6, 8, 3),
                  (7, 9, 3), (8, 10, 3), (9, 10, 2), (9, 10, 3)]:
        layer(s, *group, 6)
    finish(s, 10, 3, 6)
    assert len(s.rows) == 33 and s.full(10, 0)

    for group in [(11, 11, 3), (11, 12, 2), (12, 12, 2), (12, 13, 2),
                  (12, 14, 3), (12, 15, 4), (13, 16, 4), (13, 17, 5),
                  (14, 18, 5), (15, 19, 5), (16, 20, 5)]:
        layer(s, *group, 12)
    assert len(s.rows) == 73
    extend(s, 20, 23, 12, s.rows[-1][1], lambda: len(s.rows) == 114)
    assert len(s.space(22, 12)[1].ids) == 21
    assert len(s.space(23, 12)[1].ids) == 15
    finish(s, 23, 5, 12)
    assert len(s.rows) == 124 and len(marks(s, 24)) == 6
    return s


def save(path, system):
    def sparse(row):
        return [[j, str(weight)] for j, weight in row]
    records = [[str(x), k, list(map(str, f)), v, sparse(g), sparse(m)]
               for x, (k, f, v), (g, m) in
               zip(system.nodes[1:], system.rows[1:], system.moves[1:])]
    path.write_text(json.dumps(records))
    print("Predictor: 33 rows for dense order 11, 114 before the last five "
          "preparations, 124 for dense order 24, six reusable marks.", flush=True)


if __name__ == "__main__":
    save(Path(sys.argv[1]), build())
