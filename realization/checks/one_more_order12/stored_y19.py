"""Values y_19 and the form B on F_5 for the stored tableau (nonzero, so the method has no order 12 for all trees; CHECK.md, Section 5).
Run: python3 stored_y19.py"""
import os
import numpy as np
from mpmath import mp,mpf
import nonlinear_own as N
A=np.array([[mpf(0)]*19 for _ in range(19)],dtype=object); b=A[0].copy()
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../one_more/order12/methods/cat_s19_p12.txt")):
    w=l.split()
    if w[0]=='a': A[int(w[1])-1,int(w[2])-1]=mpf(w[3])
    elif w[0]=='b': b[int(w[1])-1]=mpf(w[2])
c=A.sum(axis=1); Y=N.F5(A,c); m=A@c-c*c/2
print("m = Ac-c^2/2 away from stage 2:",mp.nstr(max(abs(q) for q in np.delete(m,1)),3)," b_2 =",mp.nstr(b[1],3))
print("y_19 for the basis of F_5 that is the identity at stages 2..6:",[mp.nstr(q,6) for q in Y[18]])
B=(Y.T*b)@Y; print("largest |B|:",mp.nstr(max(abs(q) for q in B.ravel()),6))
