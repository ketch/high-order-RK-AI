"""Rebuild the linear correction (same recipe as build.py) and save its normalizations z_i and the
terminal row rho in normalized coordinates, so that the endpoint assembly can also be done in the
'unit-diagonal' normalization of the signed rows (R_i[i] = 1, zt = z), which the claimed tableau uses.

Usage: python3 correction_z.py DATA_DIR CHECKPOINT OUT_PKL
"""
import pickle
import sys
from pathlib import Path

from flint import fmpq as Q

import build


def main(data, ckpath, out):
    ck = pickle.load(open(ckpath, "rb"))
    pool = [Q(t) for t in ck["pool"]]
    corr, end = build.build_correction(Path(data), pool)
    build.check_predecessors(corr)
    At, r, z = build.realize(corr)
    assert [str(t) for row in At for t in row] == [t for row in ck["At"] for t in row], "At differs from checkpoint"
    n2 = len(At)
    rho = r[end] + [Q(0)] * (n2 - end - 1)
    pickle.dump({"z": [str(t) for t in z], "rho": [str(t) for t in rho], "end": end}, open(out, "wb"))
    print("saved z and rho; At identical to the checkpoint")


if __name__ == "__main__":
    main(*sys.argv[1:4])
