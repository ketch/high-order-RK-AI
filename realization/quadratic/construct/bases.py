"""Known exact methods compressed at K: stages, largest e with admissibility, dimension of the rows of order j (incl. f(0)). python3 bases.py"""
from tools import *
for name,p in (('butcher',6),('cv',8),('stepanov',10)):
    for K in range(p//2,p):
        A=base(f'{name}@{K}'); pr=profile(A,K+1); e=max(j for j,(_,ok) in enumerate(pr) if ok); L=[len(rows_of_order(A,j)[0]) for j in range(e,e+6)]
        print(f"{name}@{K}: stages {len(A)}, admissible at e={e}, dim Lambda_j for j=e..e+5: {L}")
        if len(A)==len(known(name)): break
