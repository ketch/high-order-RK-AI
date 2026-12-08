from cu2 import *
def focus(perm,N,rng,wide=1.):
    s=-.75+rng.random(N)**1.5*4; X,w=nodes(s); n=N
    e=np.sort(np.c_[X[:,0]*(.25+.417*rng.random(n)),.2+.6*rng.random(n),.5+.8*rng.random(n)],axis=1); phi=-.6+rng.random(n)*.9
    pl=list(perm); x=X[:,pl]; b=w[:,pl]; S,D,lo,hi,A,B,sv=lines(x,b,e,phi); ok=(lo<hi)&(sv>1e-9)
    t=lo+(hi-lo)*rng.random(len(lo)); Z=(S+t[:,None]*D)[ok]
    return dict(n=n,s=s[ok],x=x[ok],b=b[ok],e=e[ok],phi=phi[ok],S=Z,A=A[ok],B=B[ok],beta=np.stack([Z[:,[c for c in range(12) if U[c][1]==k]].sum(axis=1) for k in range(5)],axis=1))
if __name__=='__main__':
    rng=np.random.default_rng(1)
    for perm in itertools.permutations(range(3)):
        d=[focus(perm,40000,rng) for _ in range(8)]; P=np.concatenate([np.c_[z['s'],z['x'],z['e'],z['phi'],z['beta'],z['A'],z['B']] for z in d])
        print(perm,sum(z['n'] for z in d),len(P))
        if len(P): print('  min',P.min(axis=0).round(3).tolist()); print('  max',P.max(axis=0).round(3).tolist(),flush=True)
