"""The normalized one-end B equations. Coefficients are polynomials over Q."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'interior'),str(base/'interior/end_checks'),str(base)]
from algebra import pol, det, prim, dot
from shapes import stage,a,b

def local(n):
    # In column order P, S, R, s, beta, Z=P*n0, 1. Normalized n[0]=n_1.
    Z=pol(0)
    rows=[]
    for j in range(2,7):
        nprev=n[j-2];nj=n[j-1]
        rows.append([j*(j-1)*n[j-3] if j>2 else Z,-j*(j+1)*nprev,
                     j*nprev,-(j+1)*nj,-nj,pol(2) if j==2 else Z,(j+1)*(j+2)*nj])
    return rows
