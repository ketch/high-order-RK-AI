"""Check primary-orbit residues against the unreduced one-end equations."""
from compact_open import *
from evaluate import chart,circuit,read
from partner import opposite
def opening(st,p,k,u,branch,c,w):
    flag='F4' if st=='IIb' else 'F2'
    if branch==2 and st=='Ib':
        from shapes import regular
        rows=regular(st,flag)[4][2];b0=u
    else:
        rows,_,R,D,*_=data(st)
        f=[value(v,k,u,p) for v in rows]
        if st=='Ib':b0=-sum(i*z for i,z in enumerate(f,1))*pow(f[0],-1,p)%p
        elif st=='IIa':
            F=[(k**j-k**3*(6*k*k-15*k+10))%p for j in range(1,5)]
            b0=-sum(j*y*z for j,y,z in zip(range(2,6),F,f[1:]))*pow(f[0],-1,p)%p
        else:b0=value(R,k,u,p)*pow(value(D,k,u,p),-1,p)%p
    f=[value(v,k,u,p) for v in rows]
    bad,args=chart({'Ib':1,'IIa':2,'IIb':3}[st],k,b0,p);assert not bad
    h=[args['h'+str(i)] for i in range(1,6)];q=[args['q'+str(i)] for i in range(1,6)]
    z=[(v*h[-1]*pow(f[-1],-1,p)-y)%p for v,y in zip(f,h)]
    i=next(i for i,v in enumerate(q) if v)
    l=z[i]*pow(q[i],-1,p)%p;assert all((y-l*v)%p==0 for y,v in zip(z,q))
    args.update({'lambda':l,'c':c,'w':0 if w is None else w})
    bad,out=circuit(read('branch%d.json'%branch)['single'][flag],args,p);assert not bad,bad
    fg=opposite(out['physical_quintic'],w,p)
    if branch==3:assert fg is None
    else:assert fg and fg[0] and fg[-1]
    print('[M] full original one-end system',branch,st,flag,'at p,k,opening parameter,pencil,scale,node',p,k,b0,l,c,w)
if __name__=='__main__':
    for row in [('Ib',1013,690,582,2,7,None),('IIa',1019,40,871,2,828,None),('IIb',1013,694,941,2,395,None),
                ('Ib',1013,448,897,3,955,782),('IIa',1009,58,387,3,55,49),('IIb',1009,170,542,3,109,53)]:
        opening(*row)
