"""check_facts.py: reads the logs of hom.py and tests two facts of NOTES.md on every logged space [M]:
 F1 (Lemma 2 (i)): dim L_c <= b - 1 for every node c.  It also counts the spaces with dim L_0 = b - 1 and N_0 != L_0 (allowed:
 Lemma 2 (ii) only says that R f_0 is not in S(E_0); test_f0.py tests that) and the spaces with a singular pencil."""
import sys, re, ast
n = 0; f1 = 0; f2 = 0; f2n = 0; sing = 0
for fn in sys.argv[1:]:
    for line in open(fn):
        m = re.search(r'x=(\d+) b=(\d+) .*nodes\(c,L,N,RN\)=(\[.*?\]) sumRN', line)
        if not m: continue
        x, b, nodes = int(m.group(1)), int(m.group(2)), ast.literal_eval(m.group(3))
        n += 1
        if len(nodes) >= 31: sing += 1
        if any(L > b - 1 for c, L, N, RN in nodes): f1 += 1; print('F1 fails:', line[:160])
        for c, L, N, RN in nodes:
            if c == 0 and L == b - 1:
                f2n += 1
                if N != L: f2 += 1
print('spaces %d; F1 failures %d; spaces with dim L_0 = b-1: %d, of which N_0 != L_0: %d; singular pencils: %d' % (n, f1, f2n, f2, sing))
