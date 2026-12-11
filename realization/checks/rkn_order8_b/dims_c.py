"""Own enumeration of the dimension vectors allowed for a 7-stage method of order 8 (check of Lemma 6' and Lemma 7).

Constraints used (realization/rkn/NOTES.md, Lemmas 1-3, cut inequalities of Section 3.1), p = 8, n = 7:
  d_0 = d_1 = 0, dh_0 = 0, dh_1 in {0, 1} (Fhat_1 = span{bhat}); d, dh nondecreasing, at most n;
  Lemma 1: d_{j+2} >= d_j + 1 and dh_{j+2} >= dh_j + 1 for 1 <= j and j + 2 <= 7;
  Lemma 2: not START => d_2 >= 1; not END => dh_2 >= 1;
  cut (I), k + l <= 7, only where dim E_l = l + 1 + d_l is known (2l <= 7, or 2l <= 8 under START):
      7 >= l + 1 + d_l + dh_k  (+1 under END if 2l <= 6, Lemma 3(c));
  cut (II), k + l <= 7, only where dim Ehat_k = k + 1 + dh_k is known (2k <= 7, or 2k <= 8 under END):
      7 >= d_l + k + 1 + dh_k  (+1 under START if 2k <= 6, Lemma 3(d)).
Prints, per branch, every allowed (d_0..d_7; dh_0..dh_7) restricted to indices 0..5.
"""
import itertools

P, N, TOP = 8, 7, 7


def seqs(first):
    out = []
    for tail in itertools.product(range(N + 1), repeat=TOP + 1 - len(first)):
        s = list(first) + list(tail)
        if any(s[i] > s[i + 1] for i in range(TOP)):
            continue
        if any(s[j + 2] < s[j] + 1 for j in range(1, TOP - 1)):
            continue
        out.append(tuple(s))
    return out


def ok(d, dh, start, end):
    if not start and d[2] < 1:
        return False
    if not end and dh[2] < 1:
        return False
    for l in range(0, TOP + 1):
        for k in range(0, P - l):
            if 2 * l <= P - 1 or (start and 2 * l <= P):
                extra = 1 if (end and 2 * l <= P - 2) else 0
                if N < l + 1 + d[l] + dh[k] + extra:
                    return False
            if 2 * k <= P - 1 or (end and 2 * k <= P):
                extra = 1 if (start and 2 * k <= P - 2) else 0
                if N < d[l] + k + 1 + dh[k] + extra:
                    return False
    return True


def main():
    D = seqs((0, 0))
    H = seqs((0,))
    H = [h for h in H if h[1] <= 1]
    print(len(D), 'column sequences,', len(H), 'row sequences')
    for start, end in itertools.product((False, True), repeat=2):
        found = set()
        for d in D:
            for dh in H:
                if ok(d, dh, start, end):
                    found.add((d[:6], dh[:6]))
        name = {(False, False): 'N', (True, False): 'S', (False, True): 'E', (True, True): 'SE'}[(start, end)]
        print(f'branch {name} (START={start}, END={end}): {len(found)} vectors (indices 0..5)')
        for d, dh in sorted(found):
            print('   d =', d, ' dh =', dh)


if __name__ == '__main__':
    main()
