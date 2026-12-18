import sys
from sympy import *
import re as rx
M=int(sys.argv[1])
kp,lamp,mu,b0,b1,b2,b3,xi,sg,J,T = symbols('kp lamp mu b0 b1 b2 b3 xi sg J T')
Bs=[b0,b1,b2,b3]
loc = dict(kp=kp,lamp=lamp,mu=mu,b0=b0,b1=b1,b2=b2,b3=b3,xi=xi,sg=sg,T=T)
def Pi(t,TT): 
    r=1
    for i in range(t,M): r*= (TT+i)
    return r
e=(sg+1)*kp-lamp
N=lambda TT: (b0-(sg+1)*mu-mu*TT)*Pi(0,TT) + sum(Bs[t]*xi**t*Pi(t,TT) for t in range(1,M+1))
E=lambda TT: xi*N(TT+1)*(kp*TT+e) - (kp*N(TT)+mu*Pi(0,TT)*(kp*TT+e))*(TT+M)*(kp*TT+kp+e)
F=lambda TT: xi*N(TT) + lamp*mu*(TT-1)*Pi(0,TT)
T0=symbols('T0')
# parse lifts
lifts={}
for line in open(f'out5_{M}.txt'):
    m=rx.match(r'(LIFT\w*) (\w+) (\d+) (.*)',line.strip())
    if m:
        key=(m.group(1),m.group(2)); lifts.setdefault(key,{})[int(m.group(3))]=sympify(m.group(4).replace('^','**'),locals=loc)
nE=M+3
V=Matrix(nE,nE,lambda k,i:(T0+k)**i); W=V.inv()
Ek=[E(T0+k) for k in range(nE)]
def coefE(i): return [simplify(W[i,k]) for k in range(nE)]
PE=Poly(expand(E(T)),T); cE=[PE.coeff_monomial(T**i) for i in range(nE)]
nF=M+2
V2=Matrix(nF,nF,lambda k,i:(T0+1+k)**i); W2=V2.inv()
def coefF(i): return [simplify(W2[i,k]) for k in range(nF)]
PF=Poly(expand(F(T)),T); cF=[PF.coeff_monomial(T**i) for i in range(nF)]
def lean(x):
    s=str(x).replace('**','^')
    for a,b in [('kp',"κ'"),('lamp',"lam'"),('mu','μ'),('b0','β0'),('b1','β1'),('b2','β2'),('b3','β3'),('xi','ξ'),('sg','σ'),('T0','T0')]:
        s=s.replace(a,b)
    return '('+s+')'
def leanE(x): return lean(expand(x))
def lc(C,names): return ' + '.join(f'{lean(C[k])} * {names[k]}' for k in range(len(C)))
Enames=[f'E{k}' for k in range(nE)]; Fnames=[f'F{k+1}' for k in range(nF)]
out={}
pw={2:4,3:5}[M]
targets_E=[('mu',2)]+[('b0',2)]+[(f'b{t}',2+t) for t in range(1,M+1)]
# checks
Ek=[E(T0+k) for k in range(nE)]
for i_ in range(nE):
    assert expand(sum(W[i_,k]*Ek[k] for k in range(nE)) - cE[i_])==0
Fk=[F(T0+1+k) for k in range(nF)]
for i_ in range(nF):
    assert expand(sum(W2[i_,k]*Fk[k] for k in range(nF)) - cF[i_])==0
qE=[(leanE(cE[i_]), lc(coefE(i_),Enames)) for i_ in range(nE)]
qF=[(leanE(cF[i_]), lc(coefF(i_),Fnames)) for i_ in range(nF)]
def liftcomb(lf, prefix, n):
    return ' + '.join(f'{lean(lf.get(r,0))} * {prefix}{r-1}' for r in range(1,n+1) if lf.get(r,0)!=0)
for (v,a) in targets_E:
    lf=lifts[('LIFT',v)]
    assert expand(sum(lf.get(r,0)*cE[r-1] for r in range(1,nE+1)) - kp**a*loc[v]*xi**pw)==0
    out[('E',v)]=liftcomb(lf,'q',nE)
assert expand(cF[nF-1]-mu*(lamp-xi))==0
for t in range(M+1):
    lf=lifts[('LIFT0',f'b{t}')]
    assert expand(sum(lf.get(r,0)*cF[r-1].subs(mu,0) for r in range(1,nF+1)) - xi**(t+1)*Bs[t])==0
    out[('F0',t)]=liftcomb(lf,'p',nF)
lf=lifts[('LIFTL','b0')]
assert expand(sum(lf.get(r,0)*cF[r-1].subs(lamp,xi) for r in range(1,nF+1)) - xi*(b0-(sg+2)*mu))==0
out[('Fl',0)]=liftcomb(lf,'p',nF)
for t in range(1,M+1):
    lf=lifts[('LIFTL',f'b{t}')]
    assert expand(sum(lf.get(r,0)*cF[r-1].subs(lamp,xi) for r in range(1,nF+1)) - xi**(t+1)*Bs[t])==0
    out[('Fl',t)]=liftcomb(lf,'p',nF)
# ---- Lean text ----
def PiL(t,TT):
    fs=[f'({TT} + {i})' if i>0 else f'{TT}' for i in range(t,M)]
    return ' * '.join(fs) if fs else '1'
def chainL(t,TT):
    fs=[f'({TT} + {i})' if i>0 else f'{TT}' for i in range(0,t)]
    return ' * '.join(fs) if fs else '1'
bL=['β0','β1','β2','β3'][:M+1]
args='μ '+' '.join(bL)+' ξ σ'
NL=lambda TT: f'(β0 - (σ + 1) * μ - μ * {TT}) * ({PiL(0,TT)})' + ''.join(f' + {bL[t]} * ξ ^ {t} * ({PiL(t,TT)})' for t in range(1,M+1))
e_L="((σ + 1) * κ' - lam')"
TT='T'
txt=f'''
/-- `N(T)` of `lem:step` for `M = {M}` (TeX 346). -/
def dkN{M} ({args} T : K) : K := {NL('T')}

/-- The polynomial of eq. `eq:N` for `M = {M}` (TeX 353). -/
def dkE{M} (κ' lam' {args} T : K) : K :=
  ξ * dkN{M} {args} (T + 1) * (κ' * T + {e_L}) -
    (κ' * dkN{M} {args} T + μ * ({PiL(0,'T')}) * (κ' * T + {e_L})) * (T + {M}) *
      (κ' * T + κ' + {e_L})
'''
Tj="((j : K) - σ)"
Tj1="((j : K) - σ + 1)"
Lhyp=2*M+4
heig=' ∧ '.join(['μ = 0']+[f'{b} = 0' for b in bL])
concl="κ' = 0 ∧ μ ≠ 0 ∧ lam' = ξ ∧ β0 = (σ + 2) * μ" + ''.join(f' ∧ {b} = 0' for b in bL[1:])
bsum=' + '.join(f'{b} * X (j + {t})' for t,b in enumerate(bL) if t>0)
txt+=f'''
set_option maxHeartbeats 8000000 in
/-- **`lem:step` for `M = {M}`, no zero `X_j`** (TeX 333–385), as `dk_step1_alg`. Certificates:
Vandermonde inversion and cofactors from Singular `lift`. -/
theorem dk_step{M}_alg [CharZero K] {{jl : ℕ}} {{X v : ℕ → K}} {{κ' lam' μ {' '.join(bL)} ξ σ : K}}
    (hξ : ξ ≠ 0) (heig : ¬ ({heig}))
    (hX : ∀ j, jl ≤ j → j ≤ jl + {M+2} → X j ≠ 0)
    (hc : ∀ j, jl ≤ j → j ≤ jl + {2*M+2} → ((j : K) - σ) * X (j + 1) = ξ * X j)
    (ha : ∀ j, jl ≤ j → j ≤ jl + {M+3} → v (j + 1) = κ' * v j + μ * X j)
    (hb : ∀ j, jl ≤ j → j ≤ jl + {M+3} →
      (((j : K) + 1) * κ' - lam') * v j = β0 * X j + {bsum} - ((j : K) + 1) * μ * X j) :
    {concl} := by
  -- chains `T (T+1) ⋯ (T+t-1) X_(j+t) = ξ^t X_j`
  have hch : ∀ j, jl ≤ j → j + {M-1} ≤ jl + {2*M+2} →
'''
chains=' ∧ '.join(f'({chainL(t,Tj)}) * X (j + {t}) = ξ ^ {t} * X j' for t in range(1,M+1))
txt+=f'''      {chains} := by
    intro j h1 h2
'''
for t in range(0,M):
    txt+=f'    have c{t} := hc (j + {t}) (by omega) (by omega)\n'
txt+='    push_cast at '+' '.join(f'c{t}' for t in range(1,M))+'\n'
txt+='    have x1 : ' + f'{Tj} * X (j + 1) = ξ ^ 1 * X j := by rw [pow_one]; exact c0\n'
for t in range(2,M+1):
    txt+=f'    have x{t} : ({chainL(t,Tj)}) * X (j + {t}) = ξ ^ {t} * X j := by\n'
    txt+=f'      linear_combination ({chainL(t-1,Tj)}) * c{t-1} + ξ * x{t-1}\n'
txt+='    exact ⟨'+', '.join(f'x{t}' for t in range(1,M+1))+'⟩\n'
# B lemma generic in T for index j
def Bblock(name, jj, TT, hbn, chn):
    s=f'''    have {name} : ({TT}) * 0 + (κ' * {TT} + {e_L}) * ({PiL(0,TT)}) * v ({jj}) =
        dkN{M} {args} {TT} * X ({jj}) := by
      obtain ⟨{', '.join(f'y{t}' for t in range(1,M+1))}⟩ := {chn}
      simp only [dkN{M}]
      linear_combination ({PiL(0,TT)}) * {hbn}'''
    for t in range(1,M+1):
        s+=f' + {bL[t]} * ({PiL(t,TT)}) * y{t}'
    return s+'\n'
txt+=f'''  have hE : ∀ j, jl ≤ j → j + {M+2} ≤ jl + {Lhyp} → dkE{M} κ' lam' {args} {Tj} = 0 := by
    intro j h1 h2
    have hcj := hc j h1 (by omega)
    have haj := ha j h1 (by omega)
    have hbj := hb j h1 (by omega)
    have hbj1 := hb (j + 1) (by omega) (by omega)
    push_cast at hbj1
    have ch0 := hch j h1 (by omega)
    have ch1 := hch (j + 1) (by omega) (by omega)
    push_cast at ch1
'''
txt+=Bblock('B0','j',Tj,'hbj','ch0')
txt+=Bblock('B1','j + 1',Tj1,'hbj1','ch1')
txt+=f'''    have : dkE{M} κ' lam' {args} {Tj} * X j = 0 := by
      simp only [dkE{M}]
      linear_combination (-(κ' * {Tj} + {e_L}) * dkN{M} {args} ({Tj} + 1)) * hcj -
        ((κ' * {Tj} + {e_L}) * {Tj}) * B1 +
        ((κ' * {Tj} + {e_L}) * ({Tj} + {M}) * ({PiL(0,Tj)}) * (κ' * {Tj} + κ' + {e_L})) * haj +
        (({Tj} + {M}) * (κ' * {Tj} + κ' + {e_L}) * κ') * B0
    exact (mul_eq_zero.mp this).resolve_right (hX j h1 (by omega))
'''
txt+="  obtain ⟨T0, hT0⟩ : ∃ T0 : K, (jl : K) - σ = T0 := ⟨_, rfl⟩\n"
for k in range(nE):
    txt+=f'  have E{k} := hE (jl + {k}) (by omega) (by omega)\n'
    txt+=f'  rw [show ((jl + {k} : ℕ) : K) - σ = T0 + {k} by rw [← hT0]; push_cast; ring] at E{k}\n'
txt+='  simp only [dkE'+str(M)+', dkN'+str(M)+'] at '+' '.join(f'E{k}' for k in range(nE))+'\n'
for i_ in range(nE):
    txt+=f'  have q{i_} : {qE[i_][0]} = 0 := by linear_combination {qE[i_][1]}\n'
# F block
FL=lambda TT: f"ξ * ({NL(TT)}) + lam' * μ * ({TT} - 1) * ({PiL(0,TT)})"
Tj_="((j' : K) + 1 - σ)"
txt+=f'''  by_cases hκ' : κ' = 0
  · subst hκ'
    have hF : ∀ j, jl + 1 ≤ j → j ≤ jl + {M+2} → {FL(Tj)} = 0 := by
      intro j h1 h2
      obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
      have haj := ha j' (by omega) (by omega)
      have hbj := hb (j' + 1) (by omega) (by omega)
      have hcj' := hc j' (by omega) (by omega)
      have ch := hch (j' + 1) (by omega) (by omega)
      obtain ⟨{', '.join(f'y{t}' for t in range(1,M+1))}⟩ := ch
      push_cast at hbj {' '.join(f'y{t}' for t in range(1,M+1))} ⊢
      have : ({FL(Tj_)}) * X (j' + 1) = 0 := by
        linear_combination (-(ξ * ({PiL(0,Tj_)}))) * hbj'''
for t in range(1,M+1):
    txt+=f' - (ξ * {bL[t]} * ({PiL(t,Tj_)})) * y{t}'
txt+=f''' -
          (lam' * ξ * ({PiL(0,Tj_)})) * haj + (lam' * μ * ({PiL(0,Tj_)})) * hcj'
      exact (mul_eq_zero.mp this).resolve_right (hX (j' + 1) (by omega) (by omega))
'''
for k in range(1,nF+1):
    txt+=f'    have F{k} := hF (jl + {k}) (by omega) (by omega)\n'
    txt+=f'    rw [show ((jl + {k} : ℕ) : K) - σ = T0 + {k} by rw [← hT0]; push_cast; ring] at F{k}\n'
for i_ in range(nF):
    txt+=f'    have p{i_} : {qF[i_][0].replace(chr(954)+chr(39),"0")} = 0 := by linear_combination {qF[i_][1]}\n'
txt+=f'''    have htop : μ * (lam' - ξ) = 0 := by linear_combination p{nF-1}
    by_cases hμ : μ = 0
    · exfalso
      subst hμ
'''
for t in range(M+1):
    txt+=f'''      have z{t} : ξ ^ {t+1} * {bL[t]} = 0 := by linear_combination {out[('F0',t)]}
'''
txt+='      exact heig ⟨rfl'+''.join(f', (mul_eq_zero.mp z{t}).resolve_left (pow_ne_zero _ hξ)' for t in range(M+1))+'⟩\n'
txt+=f'''    · have hl : ξ = lam' := (sub_eq_zero.mp ((mul_eq_zero.mp htop).resolve_left hμ)).symm
      subst hl
      have w0 : ξ * (β0 - (σ + 2) * μ) = 0 := by linear_combination {out[('Fl',0)]}
'''
for t in range(1,M+1):
    txt+=f'''      have w{t} : ξ ^ {t+1} * {bL[t]} = 0 := by linear_combination {out[('Fl',t)]}
'''
txt+='      exact ⟨rfl, hμ, rfl, sub_eq_zero.mp ((mul_eq_zero.mp w0).resolve_left hξ)'+''.join(f', (mul_eq_zero.mp w{t}).resolve_left (pow_ne_zero _ hξ)' for t in range(1,M+1))+'⟩\n'
txt+='  · exfalso\n'
for (v,a) in targets_E:
    vL={'mu':'μ'}.get(v, 'β'+v[1:])
    txt+=f"    have z{v} : κ' ^ {a} * {vL} * ξ ^ {pw} = 0 := by linear_combination {out[('E',v)]}\n"
def zero(v,a):
    return f"(mul_eq_zero.mp ((mul_eq_zero.mp z{v}).resolve_right (pow_ne_zero _ hξ))).resolve_left (pow_ne_zero _ hκ')"
txt+='    exact heig ⟨'+', '.join(zero(v,a) for (v,a) in targets_E)+'⟩\n'
open(f'step{M}.lean','w').write(txt)
print('ok', len(txt))
