NODE={'c4':'(nodes a 3)','c5':'(nodes a 4)','c6':'(nodes a 5)','c7':'(nodes a 6)'}
HYP={'h45':'(h45 : nodes a 4 = nodes a 3)','h67':'(h67 : nodes a 6 = nodes a 5)',
 'ha54':'(ha : a 4 3 = 0)','hD4':'(hD4 : {Dv} 3 = 0)','ha76':'(ha : a 6 5 = 0)','hB7':'(hB7 : {Bv} 6 = 0)',
 'h1516':'(hc : (nodes a 5 = nodes a 4 ∧ nodes a 6 = nodes a 4 ∧ {Dv} 3 = 0) ∨\n      (nodes a 4 = nodes a 3 ∧ nodes a 5 = nodes a 3 ∧ {Bv} 6 = 0))'}
HN={'h45':'h45','h67':'h67','ha54':'ha','hD4':'hD4','ha76':'ha','hB7':'hB7','h1516':'hc'}
W={1:'B^T A³ D',2:'B^T A(C-c6)(C-c4) D',3:'B^T A²(C-c4) D',4:'B^T A(C-c6)A D',5:'B^T (C-c7)A(C-c4) D',
6:'B^T (C-c7)A² D',7:'B^T (C-c7)(C-c5)A D',8:'B^T A(C-c5)A D',9:'b^T A³(C-c6)(C-c4) D',10:'B^T (C-c6)(C-c4) D',
11:'B^T (C-c6)(C-c4)A² c',12:'B^T (C-c6)A³ c',13:'b^T A³(C-c6)A D',14:'B^T A(C-c6)(C-c5) D',15:'B^T A(C-c5) D',
16:'B^T (C-c5)A D',17:'B^T A(C-c4)A² c',18:'b^T A⁴(C-c4) D',19:'B^T (C-c6)(C-c4)A D',20:'B̃^T A³ D',
21:'B̃^T A(C-c5)A D',22:'B̄^T A² D',23:'B̄^T A(C-c4) D',24:'B^T A² D̄',25:'B^T (C-c7)A D̄',26:'B̄^T (C-c5)A D',
27:'B^T A(C-c6) D̄',28:'B̄^T A D̄'}
HYPDOC={'h45':'c5 = c4','h67':'c7 = c6','ha54':'a54 = 0','hD4':'D4 = 0','ha76':'a76 = 0','hB7':'B7 = 0',
 'h1516':'(c5 = c6 = c7, D4 = 0) or (c4 = c5 = c6, B7 = 0)'}
ROWS=[(1,'B','D',[],True,[]),(2,'B','D',['c4','c6'],True,[]),(3,'B','D',['c4'],True,[]),(4,'B','D',['c6'],True,[]),
(5,'B','D',['c4','c7'],True,[]),(6,'B','D',['c7'],True,[]),(7,'B','D',['c5','c7'],True,[]),(8,'B','D',['c5'],True,[]),
(9,'b','D',['c4','c6'],False,['h45','h67']),(10,'B','D',['c4','c6'],False,['h45','h67']),(11,'B','c',['c4','c6'],False,['h45','h67']),
(12,'B','c',['c6'],False,['h67','ha54']),(13,'b','D',['c6'],False,['h67','ha54']),(14,'B','D',['c5','c6'],False,['h67','hD4']),
(15,'B','D',['c5'],False,['h1516']),(16,'B','D',['c5'],False,['h1516']),(17,'B','c',['c4'],False,['h45','ha76']),
(18,'b','D',['c4'],False,['h45','ha76']),(19,'B','D',['c4','c6'],False,['h45','hB7']),
(20,'Bt','D',[],True,[]),(21,'Bt','D',['c5'],True,[]),(22,'Bb','D',[],True,[]),(23,'Bb','D',['c4'],True,[]),
(24,'B','Db',[],True,[]),(25,'B','Db',['c7'],True,[]),(26,'Bb','D',['c5'],True,[]),(27,'B','Db',['c6'],True,[]),(28,'Bb','Db',[],True,[])]
GOOD={'B':'Good','Bt':'GoodTil','Bb':'GoodBar'}; UF={'B':'uu','Bt':'util','Bb':'ubar'}
def gen(m,L,Rk,ps,isX,hy):
  out=[]
  mid=f"mid{m}"+''.join(' '+p for p in ps); midN=f"mid{m}"+''.join(' '+NODE[p] for p in ps)
  # moment
  args=[]
  if L!='b': args.append(f"{{B : LCase K}} (hB : B.{GOOD[L]} n)")
  if Rk!='c': args.append(f"{{D : RCase K}} (hD : D.{'Good' if Rk=='D' else 'GoodBar'} n)")
  if ps: args.append('('+' '.join(ps)+' : K)')
  if L=='b': lhs=f"dot 10 b (vec a ({mid} ⋆ D.L) (nodes a))"
  elif Rk=='c': lhs=f"dot 10 b (vec a (B.L ⋆ {mid}) (nodes a))"
  else: lhs=f"dot 10 b (vec a (B.L ⋆ ({mid} ⋆ D.L)) (nodes a))"
  U='n' if L=='b' else f"({UF[L]} n B.P B.Q)"
  RS=[] if Rk=='c' else ['D.R','D.S']
  def Ycall(pp): return f"Y{m} {U} "+' '.join(RS+pp)
  ldoc={'B':'any B-case left vector','Bt':'`B̃`','Bb':'`B̄`','b':'`b`'}[L]
  out.append(f"/-- **Row {m}, moment layer**: `W{m} = {W[m]}` equals `Y{m}` under (1.3) ({ldoc}). -/")
  out.append(f"theorem row{m}_moment [CharZero K] {{n : ℕ}} {{a : Tab K}} {{b : Vec K}} (h : Cat n 8 10 a b)\n    "+' '.join(args)+f" :\n    {lhs} =\n      {Ycall(ps)} := by\n  sorry\n")
  # index
  Bv,Dv='Bv','Dv'
  iargs=['(a : Tab K)']
  if L=='b': iargs.append('(b : Vec K)')
  vs=[]
  if L!='b': vs.append('Bv')
  if Rk!='c': vs.append('Dv')
  if vs: iargs.append('{'+' '.join(vs)+' : Vec K}')
  zs=[]
  if L!='b': zs.append('(hBz : BZero Bv)')
  if L=='Bb': zs.append('(hBz7 : BZero7 Bv)')
  if Rk!='c': zs.append('(hDz : DZero Dv)')
  if Rk=='Db': zs.append('(hDz4 : DZero4 Dv)')
  hs=[HYP[k].format(Bv='Bv',Dv='Dv') for k in hy]
  left='b' if L=='b' else 'Bv'; right='(nodes a)' if Rk=='c' else 'Dv'
  ilhs=f"dot 10 {left} (vec a ({midN}) {right})"
  irhs=f"X{m} a Bv Dv" if isX else '0'
  hdoc=('; hypotheses '+', '.join(HYPDOC[k] for k in hy)) if hy else ''
  out.append(f"/-- **Row {m}, index layer**: `X{m}`{' = 0' if not isX else ''} by strict lower triangularity and the zero patterns{hdoc}. -/")
  out.append(f"theorem row{m}_index "+' '.join(iargs+zs)+(('\n    '+' '.join(hs)) if hs else '')+f" :\n    {ilhs} = {irhs} := by\n  sorry\n")
  # combined
  cargs=[]
  if L!='b': cargs.append(f"{{B : LCase K}} (hB : B.{GOOD[L]} n)")
  if Rk!='c': cargs.append(f"{{D : RCase K}} (hD : D.{'Good' if Rk=='D' else 'GoodBar'} n)")
  cz=[]; zn=[]
  if L!='b': cz.append('(hBz : BZero (Bvec a b B))'); zn.append('hBz')
  if L=='Bb': cz.append('(hBz7 : BZero7 (Bvec a b B))'); zn.append('hBz7')
  if Rk!='c': cz.append('(hDz : DZero (Dvec a D))'); zn.append('hDz')
  if Rk=='Db': cz.append('(hDz4 : DZero4 (Dvec a D))'); zn.append('hDz4')
  chs=[HYP[k].format(Bv='(Bvec a b B)',Dv='(Dvec a D)') for k in hy]
  margs=' '.join(['h']+(['hB'] if L!='b' else [])+(['hD'] if Rk!='c' else [])+[NODE[p] for p in ps])
  iargsc=' '.join(['a']+(['b'] if L=='b' else [])+zn+[HN[k] for k in hy])
  if isX:
    concl=f"X{m} a (Bvec a b B) (Dvec a D) = {Ycall([NODE[p] for p in ps])}"
    pf=f"  rw [← row{m}_moment {margs}, W_split, row{m}_index {iargsc}]"
  else:
    concl=f"{Ycall([NODE[p] for p in ps])} = 0"
    if L=='b': pf=f"  rw [← row{m}_moment {margs}, vec_omul]\n  exact row{m}_index {iargsc}"
    elif Rk=='c': pf=f"  rw [← row{m}_moment {margs}, vec_omul, ← dot_leftVec]\n  exact row{m}_index {iargsc}"
    else: pf=f"  rw [← row{m}_moment {margs}, W_split]\n  exact row{m}_index {iargsc}"
  out.append(f"/-- **Row {m}**: `X{m} = Y{m}`{' (here X = 0)' if not isX else ''}. -/")
  out.append(f"theorem row{m} [CharZero K] {{n : ℕ}} {{a : Tab K}} {{b : Vec K}} (h : Cat n 8 10 a b)\n    "+' '.join(cargs+cz)+(('\n    '+' '.join(chs)) if chs else '')+f" :\n    {concl} := by\n{pf}\n")
  return '\n'.join(out)
HDR='''import {imp}

/-!
# Butcher (1985): Table 2.1, rows {r0}-{r1} (stubs)

For every row `m`: `row{{m}}_moment` (moment layer: under `Cat n 8 10`, `W_m` evaluated by
`cat_eval` equals `Y_m`, for every left/right case vector of the stated kind and every value of the
shift parameters), `row{{m}}_index` (index layer: on abstract vectors with the zero patterns and the
stated hypotheses, the nested sum equals `X_m`; the shift parameters are the nodes), and `row{{m}}`
(`X_m = Y_m`; proved from the two). Blueprint §3; interfaces `notes/b85_interfaces.md`.
{extra}-/

open Finset BigOperators

set_option linter.unusedSectionVars false

noncomputable section

namespace RK.B85

open RK

variable {{K : Type*}} [Field K]

'''
files={'Rows1':(1,9),'Rows2':(10,19),'Rows3':(20,28)}
import sys
for fn,(r0,r1) in files.items():
  body=HDR.format(imp='RKBound.B85.Table',r0=r0,r1=r1,extra='')+'\n'.join(gen(*r) for r in ROWS if r0<=r[0]<=r1)+'\nend RK.B85\n'
  open(f'/Users/user/Research/Projects/2026_high_order_exact_RK/lean/RKBound/B85/{fn}.lean','w').write(body)
print('ok')
