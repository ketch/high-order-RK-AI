"""Construct and verify simple centres on the charts with normalized moments."""
from generic import *
from math import comb
def roots():
    for j in range(p):
        if (9*j*j-23*j+15)%p==0:yield j
def datum(tag):
    if tag=='one':return Q(1),Q(0),Q(-1),2
    if tag=='a':return Q(5,6),Q(0),Q(3,5),2
    if tag=='bX':return Q(3,2),Q(2),0,1
    if tag[0]=='r':
        j=list(roots())[int(tag[1])]
        return Q(j),Q((5-3*j)%p),0,1
    raise ValueError(tag)
def leading(a,tag,y,q):
    ans=y*0
    if tag in ['ki','xx','kx']:
       for i,j,v in a:
          if {'ki':i,'xx':j,'kx':i+j}[tag]==-q:ans=ans+v*y**(i if tag=='xx' else j)
       return ans
    b,x,l,r=datum(tag)
    for i,j,v in a:
       for h in range(min(j,q//r)+1):
          for m in range(min(j-h,q-r*h)+1):
             t=q-h*r-m
             if t<=i:ans=ans+y**h*(v*comb(j,h)*comb(j-h,m)*comb(i,t)*b**(i-t)*x**(j-h-m)*l**m)
    return ans
def weights(tag):
    if tag=='ki':return -9,-7,-4
    if tag=='xx':return -7,-7,-4
    if tag=='kx':return -13,-11,-7
    if tag in ['a','one']:return 2,1,2
    return 3,3,1
def evpoly(t,d):
    z=0
    for a in t[::-1]:z=z*d+a
    return z
