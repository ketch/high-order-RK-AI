"""Certified matrix minors and fixed local coordinates shared by both constructions."""
from pathlib import Path
import sys, pickle, os
from scipy.linalg import qr
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[1]
libdir=root/'realization/checks/orders20_23_exact'
sys.path.insert(0,str(libdir))
import adj23 as ad
from opening import *
setprec(4000)
def scalar(x): return float(mid(x).str(16,False))
def tr(M): return [list(r) for r in zip(*M)]
def mix(B,v): return comb(*zip(v,B))
def pad(p,n): return list(p[:n])+[R(0)]*max(0,n-len(p))
decisions=[]
startup=[]
record_startup=True
def rational_gauge(values):
    literals=[mid(x).str(120,False) for x in values]
    startup.append(literals)
    return list(map(R,literals))
def chart_data():
    return dict(startup=startup,decisions=[list(map(int,v)) if isinstance(v,list) else bool(v) for v in decisions])

cursor=None
def choose(guess):
    global cursor
    if cursor is None: return guess()
    if cursor==len(decisions): decisions.append(guess())
    cursor+=1
    return decisions[cursor-1]
def cols(M):
    result=choose(lambda: pivot_columns(M))
    if record_startup: startup.append(list(map(int,result)))
    return result
def pivot_columns(M):
    ar=np.array([[scalar(x) for x in row] for row in M])
    return list(qr(ar,pivoting=True,mode='economic')[2][:len(M)])
def ker(M):
    sel=cols(M); free=[i for i in range(len(M[0])) if i not in sel]
    T=solve([[r[i] for i in sel] for r in M],[[-r[i] for i in free] for r in M])
    return [[R(int(j==i)) if j in free else T[sel.index(j)][k] for j in range(len(M[0]))] for k,i in enumerate(free)]
def cut(B,rows):
    return [mix(B,v) for v in ker([[ap(f,p) for p in B] for f in rows])]
def annih(pol,n): return [[R(0)]+v for v in ker([pad(p,n+1)[1:] for p in pol])]
def rank(B):
    idx=cols([pad(p,max(map(len,B))) for p in B])
    solve1([[coef(p,i) for p in B] for i in idx],[R(1)]*len(B))
