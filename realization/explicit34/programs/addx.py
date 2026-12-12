"""python3 addx.py OUT IN1 [IN2 ..]: points of a second-part search with chain length I -> I+1: a random chain node x_(I+1)
is inserted after x_I (unknowns d, a, x_2..x_I, ...). I is read from the "I" field of each line. Lines without "I" are skipped.
Only the fields "j" (if present) and "v" are written, the format read by INIT of popup2.jl."""
import sys, json, random, re
random.seed(1)
with open(sys.argv[1], 'x') as out:
    n = 0
    for fn in sys.argv[2:]:
        for l in open(fn):
            m = re.search(r'"I":(\d+)', l); v = re.search(r'"v":\[([^\]]*)\]', l)
            if not m or not v: continue
            I = int(m.group(1)); x = [float(s) for s in v.group(1).split(',')]
            for rep in range(2):
                y = x[:I+1] + [-0.1 + 1.5 * random.random()] + x[I+1:]
                out.write('{"j":9,"v":[%s]}\n' % ",".join(repr(t) for t in y)); n += 1
    print(n, "points written")
