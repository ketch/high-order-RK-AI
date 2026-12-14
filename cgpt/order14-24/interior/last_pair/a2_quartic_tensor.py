"""Integer tensors for the two A2 projections with a prescribed common-quartic end."""
from a2_quartic_sections import inputs,gram
from math import lcm,prod
from itertools import product, combinations, combinations_with_replacement
from pathlib import Path
import json,os

def forms(w,G,H,both):
    left=inputs(w,G)
    if not both:return left
    # Substitute g=(t'-H)r. Rows of each form are indexed by r, columns by q.
    forms=[[[v[j+1][i]-H*v[j][i] for i in range(4)] for j in range(4)] for v in left]
    def right_tail(w,G):
        def entry(i,j):
            fun=lambda n: (gram(n+1,j+2)-w*gram(n,j+2))/((j+1)*(j+2))
            return fun(i+1)-G*fun(i)
        return [[entry(i,j) for i in range(1,5)] for j in range(1,5)]
    den=lcm(*(v.denominator for z,y in product(range(2),repeat=2) for row in right_tail(z,y) for v in row))
    return forms+[[[int(den*v) for v in row] for row in right_tail(w,G)]]

def export(both):
    n=3 if both else 2
    points=list(product(range(2),repeat=n))
    tests={pt:forms(*pt, both=True) if both else forms(*pt,0,False) for pt in points}
    sample=tests[points[0]]
    out=[]
    for k,eq in enumerate(sample):
        def coeff(j,i,idx):
            return sum((-1)**(sum(idx)-sum(t))*tests[t][k][j][i] for t in points
                       if all(v<=h for v,h in zip(t,idx)))
        out.append([[[coeff(j,i,idx) for idx in points] for i in range(len(row))] for j,row in enumerate(eq)])
    at=(2,-3,5) if both else (2,-3)
    actual=forms(*at,True) if both else forms(*at,0,False)
    for k,form in enumerate(out):
        for j,row in enumerate(form):
            for i,values in enumerate(row):
                assert sum(v*prod(x**e for x,e in zip(at,idx)) for v,idx in zip(values,points))==actual[k][j][i]
    return {'variables':list(('w','G','H')[:n]),'monomial_exponents':points,'integer_bilinear_forms':out,
            'right_shape_dimension':len(sample[0]),'left_shape_dimension':4,
            'coefficient_matrix_shape':[210,35] if both else [126,70]}

def matrix(forms):
    n=len(forms[0]);units=[5**i for i in range(n)]
    mons=[sum(seq) for seq in combinations_with_replacement(units,4)]
    from functools import cache
    @cache
    def minor(rows,cols):
        if not rows:return {0:1}
        out={}
        for i,c in enumerate(cols):
            sign=(-1)**(i+len(cols)-1)
            for key,v in minor(rows[:-1],cols[:i]+cols[i+1:]).items():
                for j,unit in enumerate(units):
                    out[key+unit]=out.get(key+unit,0)+sign*v*forms[rows[-1]][j][c]
        return out
    return [[row.get(key,0) for key in mons] for rows in combinations(range(len(forms)),4)
            for row in [minor(rows,tuple(range(4)))]]

def run():
    data={'layout':'Each entry is the coefficient vector in monomial_exponents order. Matrix rows of each form index the right shape and columns index q. All bilinear forms must vanish.',
          'projection':'At fixed scalars take every four-row minor as a quartic in the right shape. Its coefficient matrix must have rank strictly less than its column count. This is equivalent to existence of projective shapes for these forms over the algebraic closure. Recover and check original guards and opening conditions.',
          'nonzero':['w','1-w','G','q_1','q_4','g_1','g_5','B(Jf,g)','some six-column minor of each Q_2'],
          'both_extra_nonzero':['H','r_1','r_4'],
          'one_quartic':export(False),'two_quartics':export(True)}
    p=Path(__file__).with_name('quartic-tensors.json')
    content=json.dumps(data,separators=(',',':'))+'\n'
    if os.getenv('EXPORT_QUARTIC_TENSORS')=='1':p.write_text(content)
    else:assert p.read_text()==content
    from rational import rank
    for n in (4,5):
        # Coefficients of the product of a cubic and a degree-(n-1) polynomial.
        convolution=[[[int(i+j==e) for i in range(4)] for j in range(n)] for e in range(n+3)]
        m=matrix(convolution);piv,_=rank(m,1009)
        assert len(m)==len(m[0])==len(piv)
        print('[X] square universal determinant nonzero on convolution forms; rank',len(piv))
    for both in (False,True):
        rows=matrix(forms(3,2,4,both)); size=len(rows[0])
        piv,_=rank(rows,1009)
        assert len(piv)==size
        print('[X] common-quartic projective matrix',len(rows),size,'has full column rank at the integral parameter witness modulo 1009',flush=True)
    from rational import B,A2full,cols
    def multiply(v,x):return [(a-x*b)%19 for a,b in zip([0]+v,v+[0])]
    for side,w,G,H,q,r in [('right',11,13,7,[16,9,5,1],[13,3,15,7]),
                           ('left',9,7,13,[13,3,15,7],[16,9,5,1])]:
        # Reflection uses the opposite time, interchanges the two shapes and the tails.
        f,g=multiply(q,G),multiply(r,H)
        residual=[sum(c*r[j]*q[i] for j,row in enumerate(form) for i,c in enumerate(row))%19
                  for form in forms(w,G,H,True)]
        assert not any(residual[:8]) and bool(residual[8])==(side=='left') and bool(residual[9])==(side=='right')
        assert all((f[0],f[-1],g[0],g[-1])) and A2full(f,g,w,19)
        assert min(len(rank(cols(v,19),19)[0]) for v in (f,g))==6
        assert B([0]+[v*pow(i+2,-1,19)%19 for i,v in enumerate(f)],g,19)
        print('[M] deleting only the',side,'quartic tail; prime 19; w G H',w,G,H,'q r',q,r,'residuals',residual)
if __name__=='__main__':run()
