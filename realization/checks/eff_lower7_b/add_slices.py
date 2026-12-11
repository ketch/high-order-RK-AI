"""Append k random affine linear equations (mod P) to an msolve input: positive control for a positive-dimensional
feasible system (cuts it down to finitely many points; result must not be [1] if the system has solutions over
the algebraic closure).  Usage: python3 add_slices.py in.ms k seed > out.ms"""
import sys, random
fn, k, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
lines = open(fn).read().rstrip("\n").split("\n")
names = lines[0].split(","); P = int(lines[1])
rng = random.Random(seed)
extra = []
for _ in range(k):
    extra.append("+".join(f"{rng.randrange(1, P)}*{v}" for v in names) + f"+{rng.randrange(1, P)}")
print("\n".join(lines) + ",\n" + ",\n".join(extra))
