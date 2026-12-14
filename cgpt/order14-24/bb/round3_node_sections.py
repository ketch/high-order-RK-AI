"""All scales on several bridge-node coincidences of the finite source curves."""
from ia_finite import build, normalize
from regular_b import setup, moving
from exceptional_elim import a,b,pol,sp,value,linear_places,factor_a,test_scale
from coincident import substitute


def run(st):
    if st=='Ia':
        moments,s,beta,P,Q,_,_=build()
        from ia_curve import curves
        C,=curves()[2]
        raw=[normalize(x) for x in [sp.Symbol('b'),s,beta]+[moments[j] for j in range(7)]]
        def clear(seq):
            d=pol(1)
            for _,v in seq:d*=v
            return [u*(d/v) for u,v in seq],d
        pars,pden=clear(raw[:3]);pars.append(pden)
        n,nden=clear(raw[3:])
        guard=a*b*(a-1)*(b-1)*(a-b)*pden*nden
        tests=[('sum zero',-a),('T=2D',2*a),('D=2T',a/2),('sum one',1-a)]
    else:
        _,pars,n,P,Q,_=setup(st)
        C,=[v for v in moving(st) if v.deg()[1]]
        t,s,be,u=pars
        guard=b*u*t*(t-b*u)
        if st=='Ib':
            guard*=a*(a-1)*(2*a*a-6*a+5)*(b-a)*(t-a*u)*(2*a-5)
        else:
            guard*=a*(a-1)*(6*a*a-15*a+10)*(a-2)
        # All singular pencils and exceptional verticals discarded here
        # were excluded separately in verticals.py and pencil_lines.py.
        tests=[('D=1',pol(1)),('D=1/2',pol('1/2'))]
        if st=='IIa':tests.append(('D=k',a))
    for name,node in tests:
        def sub(z):
            if node.deg()[0]<1:return substitute(z,node)
            # Replacing a by (b-constant)/slope keeps the remainder in b.
            c0=node.rem(a);slope=(node-c0)/a
            return pol(str(z.rem(a-(b-c0)/slope)).replace('b','a'))
        eq=sub(C);guard0=sub(guard)
        assert eq
        if not guard0:
            assert st=='IIa' and name=='D=k'
            assert any(not sub(v) for v in [pars[-1],pars[0],pars[0]-b*pars[-1]])
            print('[X]',st,name,'violates a first-pivot or distinct-node guard on the whole section',flush=True)
            continue
        rows=[list(map(sub,v)) for v in (n,P,Q,pars)]
        degs=[]
        for L,mult in factor_a(eq):
            if not guard0.rem(L):continue
            found=None
            for p in sp.primerange(1009,6000):
                for z in linear_places(L,p):
                    if not value(guard0,z,0,p):continue
                    n0,u,v,par=rows
                    # Use the actual degrees on the algebraic orbit.
                    def trim(row):
                        row=list(row)
                        while row and not row[-1].rem(L):row.pop()
                        # c is a unit. Strip exact powers only after restricting
                        # to this algebraic node orbit.
                        while row and not row[0].rem(L):row.pop(0)
                        return row
                    u,v=trim(u),trim(v)
                    if not u or not v:continue
                    physical_D=z if st=='Ia' else value(node,z,0,p)
                    result=test_scale(p,z,0,n0,u,v,par,node_value=physical_D)
                    if result:found=(p,z,result);break
                if found:break
            assert found,(st,name,L.deg())
            degs.append((L.deg()[0],mult,found))
        print('[X]',st,name,'entire nonboundary section; node orbits and scale certificates',degs,flush=True)


if __name__=='__main__':
    import sys
    run(sys.argv[1])
