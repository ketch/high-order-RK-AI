"""Independent interval residual check on all 3,047 dense-output trees."""
from predict22 import certify,root,iv,b,F
from iv import ten
import sys
sys.path.insert(0,str(root/'realization/moderate/explicit3'))
from real import trees

def audit(A,B,marks):
    m=[(iv(1),19)]+list(zip(marks,range(26,30)))
    stages={};density={};count=0;worst=0
    for n in range(1,12):
        stages[n]=[];density[n]=[]
        for forest in trees(n):
            phi=[iv(1)]*30;gamma=n
            for k,j in forest:
                phi=[x*y for x,y in zip(phi,stages[k][j])]
                gamma*=density[k][j]
            stage=[b.dot(row,phi) for row in A]
            errs=[b.dot(r,phi)-(F(n,gamma) if i==n-1 else 0) for i,r in enumerate(B)]
            errs += [stage[i]-b.pw(x,n)[-1]/gamma for x,i in m]
            assert all(v.has0() for v in errs),(n,count)
            worst=max(worst,max(v.mag() for v in errs))
            stages[n].append(stage);density[n].append(gamma);count+=1
    assert count==3047
    print('All',count,'trees, eleven dense rows and five noninitial marks: residuals enclose zero; maximum absolute upper bound',ten(worst))
if __name__=='__main__':audit(*certify())
