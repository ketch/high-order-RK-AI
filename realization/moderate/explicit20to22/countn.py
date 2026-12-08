"""Heuristic count [H] for second parts that start with the 15-stage openings of NOTES.md, Section 3: u_7, u_8, u_9 = 2, 5, 8 (free row of order 9), u_j = j for j >= 10; no parameters.
A stage of order j has u_j - 2u_(j-1) + u_(j-2) parameters (stages with a negative number are not used). Before the chain: w = u_e, l = u_(e-1); chain: w + w(w+1)/2 - l(l+1)/2 equations, x_1 does not occur in them.
Repeated nodes forced by identities are NOT subtracted (for e = 9 there is one).   python3 countn.py"""
import itertools
FIRST={7:(18,5,1),8:(22,5,1),9:(26,6,4),10:(30,6,1),11:(36,7,1)}            # stages, chain, free parameters (scale, marks)
def run(e,R0):
    best={}
    def rec(u,n,s,o):
        if n==0:
            w,l=u[e],u[e-1]
            if w<1 or u[e-2]>0: return
            k=(w,l)
            if k not in best or best[k][0]<s: best[k]=(s,o)
            return
        for j in range(o[-1] if o else 8,e+1):
            p=u[j]-2*u[j-1]+u[j-2]
            if p<0 or u[j]==0: continue
            rec([max(0,x-1) if i<=j else x for i,x in enumerate(u)],n-1,s+p,o+(j,))
    rec([0]*7+[1,4,8]+list(range(10,16)),R0-16,1,(8,)); return best          # 16' must have order 8 (NOTES.md, Section 4)
if __name__=='__main__':
    for e in (8,9,10,11):
        for K,(F,I,mp) in FIRST.items():
            if e>K+1: continue
            for R0 in range(15,32):
                L=[(s+1+mp+I-1-(w+w*(w+1)//2-l*(l+1)//2),w,l,o) for (w,l),(s,o) in run(e,R0).items() if w<=I]
                L=[x for x in L if x[0]>=0]
                if L: L.sort(reverse=True); print("order %d: %d stages  K %d e %d R0 %d:"%(K+e+3,F+I+R0,K,e,R0),"; ".join("surplus %d w %d l %d orders %s"%x for x in L[:3])); break
