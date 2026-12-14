"""Independent small examples for the two integer interpolation certificates."""
from compact_open import a,b,pol
from algebra import deflate_norm,grid_norm,scale_resultant
def associate(f,g):
    assert f and g
    q=f/g
    assert q and q.deg()==(0,0)
def run():
    F=[a+b,a*b-2,b-1];H=[b+3,2*a-b,a+b+1]
    associate(grid_norm(F,H),scale_resultant(F,H))
    # A shared scale point at (a,b)=(1,2); changing only the constant
    # removes it. Both true leading coefficients are units at the point.
    F=[a+b-3,pol(1),pol(1)];H=[a-1,b,pol(1)]
    v=grid_norm(F,H);assert not v.rem(a-1).rem(b-2)
    H[0]+=2
    assert grid_norm(F,H).rem(a-1).rem(b-2)
    # Both inputs lose b-degree at a=64 and just one loses degree at 65.
    C=(a-64)*b*b+a+b;D=(a-64)*(a-65)*b*b+a-2
    bound=a-3
    D=D*bound
    R,es=deflate_norm(C,D,[bound])
    associate(C.op(b'r',D),R*bound**es[0])
    print('[X] integer projection controls: direct resultants, planted root, removed root and degree drops')
if __name__=='__main__':run()
