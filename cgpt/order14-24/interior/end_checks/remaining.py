"""Save the minimal regular and quartic components of the last two chart systems."""
import json,os
from pathlib import Path
from free_slices import curves
from exceptional_f2 import *
def write():
    h,q,rc,ps,old=regular('IIb','F2')
    (m,n),_=prim(old[:2])
    shape,_=prim([n*u-m*v for u,v in zip(h,q)])
    guard=rc*a*(a-1)*n*shape[0]*shape[-1]
    C,=[z for z in tail_test(shape,q).factors() if guard.rem(z)]
    U,C3,T=curves()
    data={'variables':{'a':'k','b':'x','z':'extra root of a common-quartic shape','c':'physical opening scale','w':'physical middle node for A2'},
          'coefficient_order':'ascending, starting at t for shapes and at z^0 for the tail',
          'regular':{'curve':str(C),'shape':list(map(str,shape)),'flag_pair':list(map(str,[m,n])),
                     'nonzero':[str(z) for z in (a,a-1,rc,n,shape[0],shape[-1])],
                     'branches':[2,3]},
          'common_quartic':{'curve':str(C3),'quartic':list(map(str,U)), 'shape':'(t-z)*quartic',
                            'tail':list(map(str,T)), 'branches':[3]},
          'further_equations':{'2':'branch2.json','3':'branch3.json','opening_chart':3,'flag':'F2'}}
    txt=json.dumps(data,sort_keys=True,indent=2)+'\n'
    dest=Path(__file__).with_name('remaining.json')
    if os.environ.get('REFRESH_REMAINING')=='1':dest.write_text(txt)
    else:assert dest.read_text()==txt
    print('[X] last ordinary II-beta F2 shape coordinates and curve factors reproduced')
if __name__=='__main__':write()
