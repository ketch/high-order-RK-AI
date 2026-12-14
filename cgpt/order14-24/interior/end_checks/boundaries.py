"""Exact identities on the I-beta and II-alpha opening boundaries."""
from slices import *
from algebra import jj,tt,cof,qcols,det,pad,dot
from shapes import stage,a,b
from fractions import Fraction as Fr

def run():
    h,r,content,N,_=stage('Ib')
    assert all(not (v-expected/60).rem(a-1) for v,expected in zip(N,[b]+[pol(-j*(j-1)//2) for j in range(2,7)]))
    assert not N[0].rem(a).deg()[0] and N[0].rem(a)
    assert all(not v.rem(a) for v in N[1:])
    s=1+b
    h=[pol(v) for v in (0,-1,4,-5,2)]
    r=[-2*pol(1),9*s,-12*s,5*s,pol(0)]
    F=[s]+[pol(i) for i in range(2,6)]
    for v in (h,r):
        assert not dot(v,F) and not dot(v,N).rem(2*a-1) and not dot(jj(v),N).rem(2*a-1)
    f=[u+a*v for u,v in zip(h,r)]
    rows=[pad(v,6) for v in (h,r,tt(h),tt(r),[420*z for z in jj(f)])]
    minor=det([row[:2]+row[3:] for row in rows])
    assert not (minor-560*(1-s)*(1+9*s*a))
    p=[a]+[pol(z) for z in (-9,24,-25,9)]
    assert not (tail_test(p,h)-Fr(3,560)*a*a*(1-a))
    print('[X] I-beta x=0 or 1 forces f_1=0; at x=1/2 the flag and tail force d=0')
    L=6*a*a-15*a+10
    _,_,_,N,_=stage('IIa')
    expect=[b]+[j*a**(j-1) for j in range(2,6)]
    assert all(not (z-h).rem(L) for z,h in zip(N,expect))
    print('[X] II-alpha quadratic boundary: N(f)=f\'(k)+(b-1)f_1')
if __name__=='__main__':run()
