from checkhigh import *
counts=dict(ed=1462,uc=1226,ns=423,di=418,ti=1032,dz=21,tz=52,af=54,onef=54,bXf=126,r0f=132,r1f=132,xxi=70,xxf=212,kif=185,kxi=17,kxf=35)
def check():
 for t,m in counts.items():
    h,*v=map(R,centres[t])
    assert deg(h)==m
    if t in ('ed','uc','ns','di','ti','dz','tz'):point(t,h,v)
    else:verify(t)
def control():
 h,*v=map(R,centres['ns']);v[1]=v[1]+1
 try:point('ns',h,v)
 except AssertionError:print('rejected shifted X')
 else:raise ValueError('control')
if __name__=='__main__':check();control()
