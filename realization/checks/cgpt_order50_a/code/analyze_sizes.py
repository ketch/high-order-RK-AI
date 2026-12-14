"""Sizes of the exact data in build.py's checkpoint (to plan the endpoint assembly).
Usage: python3 analyze_sizes.py OUT_DIR"""
import os
import pickle
import sys
import time

from flint import fmpq as Q, fmpz

t0 = time.time()
ck = pickle.load(open(os.path.join(sys.argv[1], "checkpoint.pkl"), "rb"))
L = lambda v: [Q(t) for t in v]
bits = lambda t: max(int(t.numerator).bit_length(), int(t.denominator).bit_length())
A = [L(r) for r in ck["A"]]
Yb = [L(r) for r in ck["Yb"]]
Fb = [L(r) for r in ck["Fb"]]
At = [L(r) for r in ck["At"]]
print("loaded %.0fs" % (time.time() - t0), flush=True)
n1 = ck["n1"]
print("predictor rows: max bits", max(bits(t) for r in A for t in r),
      "total bits", sum(int(t.numerator).bit_length() + int(t.denominator).bit_length() for r in A for t in r))
print("correction At: max bits", max(bits(t) for r in At for t in r),
      "total bits", sum(int(t.numerator).bit_length() + int(t.denominator).bit_length() for r in At for t in r))
B = Yb + Fb
print("basis rows (Yb, Fb): max bits", max(bits(t) for r in B for t in r))
for name, rows in (("Yb", Yb), ("Fb", Fb)):
    for k, r in enumerate(rows):
        den = fmpz(1)
        for t in r:
            den = den.lcm(t.denominator)
        print(name, k, "row lcm of denominators bits", den.bit_length(), "max entry bits", max(bits(t) for t in r),
              flush=True)
# lcm of denominators per column over the 45 basis rows
cl = []
for l in range(n1):
    den = fmpz(1)
    for r in B:
        den = den.lcm(r[l].denominator)
    cl.append(den.bit_length())
print("per-column lcm of basis denominators: max bits", max(cl), "min", min(cl))
print("done %.0fs" % (time.time() - t0))
