"""count.py: the count of growth9b, Section 6, done case by case from the dimension bounds (no closed formulas)."""
def L(k,new):                       # lower bound for d_k at an end with a tableau (5 <= k <= p-4): d_5 >= 5, steps of 2, and d_9 >= 14 if new
    return 14+2*(k-9) if new and k>=9 else 5+2*(k-5)
H1=lambda k:6+2*(k-5)               # right end, bA != b(1-C), with an end column (dim hat-F_5 >= 6)
H0=lambda k:7+2*(k-5)               # right end, bA != b(1-C), no end column (dim hat-F_4 >= 5, lem:two also for k = 4)
known={18:39,19:43,20:47,21:52,22:56,23:60,24:65,25:71,26:76,27:83,28:89,29:94,30:100,31:109}
print(' p  old  new   cases: bA = b(1-C) / end column, bA != b(1-C) / no end column   best method (README)')
for p in range(18,32):
    r=[]
    for new in (False,True):
        q=p//2; k=p-1-q; assert 2*q<=p and q<=p-4 and k<=p-4; E=q+1+L(q,new); odd=p%2     # odd p: the end column is outside E_q and is killed by hat-F_q
        c=(E+L(k,new)+odd,E+H1(k)+odd,E+H0(k)) if new else (E+L(k,False)+odd,E+L(k,False)+odd,E+L(k,False)+odd)
        r.append((min(c),c))
    q=p//2; f=35 if p==18 else (5*q-9 if p%2==0 else 5*q-6); assert r[1][0]==f and r[0][0]==(5*q-8 if p%2 else 5*q-11) and f<=known[p]
    print('%2d  %3d  %3d   %s   %d'%(p,r[0][0],r[1][0],' / '.join(map(str,r[1][1])),known[p]))
