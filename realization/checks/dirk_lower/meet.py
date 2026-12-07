"""Groebner basis test over Q of the last step of Lemma E (type O, dimensions 1,2,3,5,6 of F_3..F_7 impossible).   python3 meet.py DIR  writes DIR/meet_*.sing, DIR/indep_*.sing and control runs
Rows: s1, s2, s3, s4 (levels 3, 4, 5, 5) at the relevant stages 2..5, r1 (level 6) at the 6th, r2, r3 (level 7).  Equations as in groebner.py (type O).
Upper part, from the runs O6_* (Lemma B(ii)): r2 A = k r2 + r1, r2 D = (xi + th k) r2 + th r1, (j+1-th) m_{j+1}(r2) = xi m_j(r2), with S1 (a: xi = 0, b: xi = 1): th = 4, or S2: th = -2, xi = 1 (xi = 1 by scaling
of A, D), and r3 D = xi r3 + (th+1) r2, so that D diagonal gives (th k) y = th+1, i.e. k != 0.  So the moments of r1, j <= 6, are known up to k.
Lower part: s3 over s2 is of case 1 (runs C4_O_*); then (j+1-t3) m_{j+1}(s3) = x3 m_j(s3), j <= 4.  s2 over s1 of case 1 or 0.  s4 over s2, s3.  D diagonal at the stages of s3, s4, r1, r2.
G = r1(A-k1) and H = r1(D-l1) lie in <s3,s4>, and they are independent already as sequences of moments 1..5 (runs indep_*: all 2x2 minors vanish only if k = 0).  So s3 = p G + q H, s4 = p' G + q' H, and
H = (p s4 - p' s3)/(p q' - p' q), so the coefficient of s4 in r1 D is p/(p q' - p' q).
Control: without the rule for D at the stage of r1 there are solutions (S1 with xi = 0)."""
import sys, os
from fractions import Fraction as Q
from groebner import cover
def fact(n): return 1 if n < 2 else n*fact(n-1)
FAM = {'S1a': (0, 4), 'S1b': (1, 4), 'S2': (1, -2)}
def upper(fam):
    xi, th = FAM[fam]; x = {j: (Q(1, fact(j-4))*(xi if j > 4 else 1) if j >= 4 else Q(0)) if th == 4 else Q(1, fact(j+2)) for j in range(1, 8)}; assert all((j+1-th)*x[j+1] == xi*x[j] for j in range(1, 7))
    return [f'poly r{j}={x[j+1]}-k*({x[j]});' for j in range(1, 7)] + [f'poly G{j}=r{j+1}-k1*r{j}; poly H{j}={j+1}*r{j+1}-l1*r{j};' for j in range(1, 6)]
def text(fam, c2, tag, control=False):
    xi, th = FAM[fam]; par = 'ik,id,y1,y2,y3,y4,b42,b43,a43,k2,l2,t2,k3,x3,t3,k4,l4,p,q,pp,qq,k1,l1,k'
    d = upper(fam) + ['poly l3=x3+t3*k3;'] + [f'poly z{j}=p*G{j}+q*H{j}; poly w{j}=pp*G{j}+qq*H{j};' for j in range(1, 6)] + [f'poly s{j}=z{j+1}-k3*z{j};' for j in range(1, 5)]
    eq = ['k*ik-1', '(p*qq-pp*q)*id-1'] + [f'({j+1}-t3)*z{j+1}-x3*z{j}' for j in range(1, 5)]
    eq += [f'({j+1}-t2)*s{j+1}-(l2-t2*k2)*s{j}' if c2 else f's{j+1}-k2*s{j}' for j in (1, 2, 3)] + ([] if c2 else ['t2'])
    for j in range(1, 5): eq += [f'w{j+1}-k4*w{j}-a43*z{j}', f'{j+1}*w{j+1}-l4*w{j}-b43*z{j}-b42*s{j}']
    eq += ['(l2-l3)*y3-t3', '(l3-l4)*y4-b43', f'(l1-{xi}-({th})*k)*y2-({th})', 'y1' if control else '(l4-l1)*y1-p']
    o = ['int cnt; int bad; int st=rtimer;', f'ring R=0,(t0,t1,{par}),dp; option(redSB); ideal H; ideal J;'] + d + ['ideal GG=' + ',\n '.join(eq) + ';']
    for E in (['a43-1'], ['a43', 'b43-1'], ['a43', 'b43', 'b42-1']):
        for Z, N in cover(1, 4):
            h = E + [f's{j}' for j in Z] + [f's{j}*t{t}-1' for t, j in enumerate(N)] + ['t0', 't1'][len(N):]
            o.append(f'H=GG,{",".join(h)}; J=std(H); cnt++; if(J[1]!=1){{bad++; "SOLUTIONS","{E[-1]} zero {Z} nonzero {N}","dim",dim(J);}}')
    o.append(f'"RESULT {tag}: systems",cnt,"with solutions",bad,"seconds",(rtimer-st); quit;'); return '\n'.join(o)
if __name__ == '__main__':
    os.makedirs(sys.argv[1], exist_ok=True); w = lambda n, t: open(os.path.join(sys.argv[1], n + '.sing'), 'w').write(t)
    for fam in FAM:
        for c2 in (0, 1): n = f'meet_{fam}_{c2}'; w(n, text(fam, c2, n))
        minors = ','.join(f'G{i}*H{j}-G{j}*H{i}' for i in range(1, 6) for j in range(1, i)); n = f'indep_{fam}'
        w(n, '\n'.join(['ring R=0,(ik,k1,l1,k),dp; option(redSB);'] + upper(fam) + [f'ideal J=std(ideal(k*ik-1,{minors})); "RESULT {n}: systems 1 with solutions",(J[1]!=1),"seconds 0"; quit;']))
    w('control_S1a_1', text('S1a', 1, 'control_S1a_1', True)); w('control_S1b_1', text('S1b', 1, 'control_S1b_1', True))
