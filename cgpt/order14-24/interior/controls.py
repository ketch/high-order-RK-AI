"""Check the Gram identity and specialize the same exported circuits at planted points."""
from math import factorial
from fractions import Fraction
import sympy as sp
from evaluate import chart,circuit,read,vec
from fiber import K,cols,compact,rank
from partner import opposite

def gram():
    B=lambda i,j:Fraction(factorial(i)*factorial(j),factorial(i+j+1))
    G=sp.Matrix(6,6,lambda i,j:B(i+1,j+1))
    assert list(G.inv()[0,:])==[-56*(7-i)*K[i-1] for i in range(1,7)]
    assert all(not sum(a*B(i,j) for i,a in enumerate(K,1)) for j in range(1,7))
    print('[X] inverse moment matrix, first row:',list(G.inv()[0,:]),'; seven-term kernel verified')

def core(branch,w,f,g):
    p=17
    data=read('branch%d.json'%branch)
    for v,node in ((f,w),(g,1-w)):
        # The plane spanned by v and theta(v) obeys the F4 flag.
        # This control supplies a plane, independently of the opening-state locus.
        q=[(i-5)*x for i,x in enumerate(v,1)]
        for c in (1,5):  # repeat in different opening units
            h=[u*pow(c,i-5,p)%p for i,u in enumerate(v,1)]
            qq=[u*pow(c,i-5,p)%p for i,u in enumerate(q,1)]
            args=dict(**vec('h',h),**vec('q',qq),c=c,w=node,**{'lambda':0})
            fails,out=circuit(data['single']['F4'],args,p)
            assert not fails and out['physical_quintic']==v
    for source,expected,node in ((f,g,w),(g,f,1-w)):
        recovered=opposite(source,node if branch==3 else None,p)
        assert recovered and recovered[0]
        assert all((z*expected[0]-y*recovered[0])%p==0 for z,y in zip(recovered,expected))
    args=dict(**vec('f',f),**vec('g',g),w=w)
    assert not circuit(data['joint'],args,p)[0]
    if branch==3:
        args['w']+=1
        assert 'central_block' in circuit(data['joint'],args,p)[0]
    else:
        args['g3']+=1
        assert 'central_edge' in circuit(data['joint'],args,p)[0]
    print('[M] exported F4 plane and joint circuits, two scales, F_17, branch',branch,'w',w if branch==3 else 'unused','f',f,'g',g)

def opening_witnesses():
    points=read('sample_points.json')
    assert len(points)==40
    counts={2:0,3:0}
    for key,point in sorted(points.items()):
        branch,index,flag=key.split('/')
        branch,index=int(branch),int(index)
        p,a,b,l,c,w,full=point
        problem=read('branch%d.json'%branch)['single'][flag]
        bad,inputs=chart(index,a,b,p)
        assert not bad
        inputs.update(c=c,w=w,**{'lambda':l})
        failed,data=circuit(problem,inputs,p)
        if branch==2:
            assert failed==([] if full else ['scale_derivative'])
        else:
            # On this unit minor the entire node_identity group consists of
            # exactly two coefficient equations; delete only the linear one.
            f=[(inputs['h'+str(i)]+l*inputs['q'+str(i)])%p for i in range(1,6)]
            rows=cols(f,p)
            _,pi=compact(rows,p)
            M=[[r[i] for r in rows]+[K[i]*pow(c,i,p)%p] for i in pi]
            piv,R=rank(M,p)
            assert piv==list(range(6))
            E=[r[-1] for r in R];z=w*pow(c,-1,p)%p
            assert (E[0]+z*E[1]+z*z*E[2])%p==0
            assert ((E[3]+z*E[4])%p==0)==full
            assert failed==([] if full else ['node_identity'])
        counts[branch]+=full
        print('[M] one-end',key,'at',p,'full' if full else 'one equation deleted')
    print('[M] all 40 opening/flag systems admit one-equation deletion controls;',
          'full one-end positives',counts)
if __name__=='__main__':
    gram()
    opening_witnesses()
    core(2,0,[1,15,14,0,1],[16,1,12,3,3])
    core(3,3,[1,11,10,11,1],[12,7,2,15,5])
