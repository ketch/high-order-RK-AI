"""Find prime-field witnesses after omitting the coefficient of t^7.
Right node data are in units of the nonzero right opening scale.
"""
import itertools
import math
from certificate import K, moments, ialpha, common
from implicit import independent_relations
from mixed_beta import mixed_equations

def red(q,p):return int(q.numerator)*pow(int(q.denominator),-1,p)%p
def val(poly,f,p):return sum(red(a,p)*math.prod(pow(x,n,p) for x,n in zip(f,e)) for e,a in poly.items())%p
def key(values,p):
    pivot=next((a%p for a in values if a%p),None)
    if pivot is None:return None
    return tuple(a*pow(pivot,-1,p)%p for a in values)
def mixedval(q,n,X,p):
    if q[0]=='n':return n[q[1]]
    if q[0]=='h':return (n[q[1]+1]-X*n[q[1]])%p
    if q[0]=='s':return q[1]*mixedval(q[2],n,X,p)%p
    args=[mixedval(a,n,X,p) for a in q[1]]
    return (sum(args) if q[0]=='+' else math.prod(args))%p

def dictionary(state,p):
    data={}
    for c in range(1,p):
        if state=='Ia':
            n=[j*(j-1)*c**(j-2) for j in range(3,7)]
            data[key(n,p)]=(c,)
        if state=='IIa':
            for k in range(2,p):
                a=k**3*(6*k*k-15*k+10)%p
                n=[j*(k**(j-1)-a)*c**j for j in range(2,7)]
                data[key(n,p)]=(c,k)
        if state in ('Ib','IIb'):
            for k in (range(2,p) if state=='IIb' else (0,)):
                a=k**3*(6*k*k-15*k+10)%p
                for x in range(p):
                    start=1 if state=='IIb' else 2
                    P=[0]*start+[1]; T=[0]*(start+1)
                    for j in range(start,6):
                        P.append(x*P[-1]%p)
                        T.append((x*T[-1]+(k**j-a if state=='IIb' else j))%p)
                    def cut(v):
                        if state=='Ib':return (2*v[6]-6*v[5]+5*v[4])%p
                        return (4*v[6]-(9+6*k)*v[5]+(5+15*k)*v[4]-10*k*v[3])%p
                    A,B=cut(T),-cut(P)
                    n=[(A*P[j]+B*T[j])*pow(c,j,p)%p for j in range(start,7)]
                    if key(n,p):data[key(n,p)]=(c,k,x)
    return data

def check():
    states=['Ia','Ib','IIa','IIb']
    missing=set(states)
    ms=moments(); mixed=mixed_equations()
    right={s:independent_relations(s,4) for s in ('Ib','IIa')}
    kg=common()
    for p in (17,19,23,29,31,37,41,43,47,53,59,61):
        if not missing:break
        tables={s:dictionary(s,p) for s in sorted(missing)}
        inv=[0,0]+[pow(j*(j-1),-1,p) for j in range(2,8)]
        for u,v,w in itertools.product(range(p),repeat=3):
            if not missing:break
            # Insist on two distinct finite physical roots of the quadratic.
            if not v or pow((u*u-4*v)%p,(p-1)//2,p)!=1:continue
            f=[0,1]
            for j in range(2,6):
                f.append((K[j]-u*f[j-1]-(v+w*inv[j])*f[j-2])%p)
            if not f[5] or (u*f[5]+(v+w*inv[6])*f[4]-K[6])%p:continue
            if ((v+w*inv[7])*f[5]-K[7])%p==0:continue
            n=[val(g,f[1:],p) for g in ms]
            for s in sorted(missing):
                start={'Ia':3,'IIb':1}.get(s,2)
                parameters=tables[s].get(key(n[start:],p))
                if parameters is None:continue
                assert any(val(g,f[1:],p) for g in kg)
                if s=='Ia':assert not any(val(g,f[1:],p) for g in ialpha())
                if s in right:assert not any(val(g,n[2:],p) for g in right[s])
                if s=='IIb':
                    c,k,x=parameters
                    assert not any(mixedval(g,n,c*x%p,p) for g,_,_ in mixed)
                print(s,"drop t^7: p =",p,"f =",f[1:],"u,v,w =",(u,v,w),
                      "right parameters =",parameters,"residual =",((v+w*inv[7])*f[5]-K[7])%p,flush=True)
                missing.remove(s)
    assert not missing,missing
if __name__=='__main__':check()
