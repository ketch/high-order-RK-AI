import itertools
FIRST={7:(18,4,1),8:(22,5,1),9:(26,5,4),10:(30,6,1),11:(36,6,1)}
def count(K,e,seq):
    F0,g,mp=FIRST[K]; I=K+2-g; u=[0]*6+[3,6]+list(range(8,20)); u[5]=1; tr=[]
    for j in seq:
        tr.append(u[j]-2*u[j-1]+u[j-2])
        for i in range(1,j+1): u[i]=max(0,u[i]-1)
        if u[j]<0: return None
    w=u[e]
    if w>I or w<=0: return None
    return (2+mp+sum(tr)+I-w-w*(w+1)//2+u[e-1], seq, w, u[e-2:e+1], tr)
if __name__=='__main__':
    for K,e in ((8,9),(9,9),(10,9)):
        L=[]
        for seq in itertools.product((7,8,9),repeat=9):
            r=count(K,e,seq)
            if r and r[0]>=-1 and min(r[4])>=-1: L.append(r)
        L.sort(key=lambda r:(min(r[4])<0,-r[0])); print(K,e,len(L))
        for r in L[:25]: print("  ",r)
