// Self pairs of type A: for a given v0 over F_q (coefficients of t..t^5), all (w, w') in F_q x F_q (w = c_12 of the left end,
// w' of the right end) for which the test of the three middle stages of ../order15_27 (mid.h, middle(): Prop. 3) passes, with
// L = <Jv0,(t-w)v0, tJv0, t(t-w)v0, J^2 v0>, U = <Jv0,(t-w)v0>, and the same with w' at the right end.
// usage: selfmid q v1 v2 v3 v4 v5      (mid.h is the unchanged copy from ../order15_27)
#include "mid.h"
int main(int ac,char**av){ q=atoi(av[1]); init(); V v0(9,0); for(int i=0;i<5;i++) v0[i]=md(atoll(av[2+i]));
  auto Lb=[&](int w,vector<V>&L,vector<V>&U){ V u1=J(v0),u2=lin(1,T(v0),q-w%q==q?0:q-w,v0); if(w%q==0) u2=T(v0); L={u1,u2,T(u1),T(u2),J(u1)}; U={u1,u2}; Mat M=L; V p; return rref(M,9,p); };
  long npass=0,nr3=0,ndeg=0;
  for(int w=0;w<q;w++) for(int wp=0;wp<q;wp++){ vector<V> L,U,Lp,Up; int r1=Lb(w,L,U), r2=Lb(wp,Lp,Up); if(r1<5||r2<5){ ndeg++; continue; }
    int m=middle(L,Lp,U,Up); if(m) { npass++; printf("PASS q %d w %d w' %d (middle returns %d)\n",q,w,wp,m); } }
  printf("q %d v0 %d %d %d %d %d: pairs (w,w') passing %ld, degenerate L %ld\n",q,v0[0],v0[1],v0[2],v0[3],v0[4],npass,ndeg); }
