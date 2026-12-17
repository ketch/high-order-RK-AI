// A pair of v0 (left) and v0' (right) over F_q: all (w, w') in F_q^2 for which the middle-block test of [O] (mid.h, Prop. 3)
// passes, with L = <Jv0,(t-w)v0,tJv0,t(t-w)v0,J^2v0>, U = <Jv0,(t-w)v0>, and the same at the right end.
// usage: pairmid q v1..v5 w1..w5
#include "mid.h"
int main(int ac,char**av){ q=atoi(av[1]); init(); V a(9,0),b(9,0); for(int i=0;i<5;i++){ a[i]=md(atoll(av[2+i])); b[i]=md(atoll(av[7+i])); }
  auto Lb=[&](const V&v0,int w,vector<V>&L,vector<V>&U){ V u1=J(v0),u2=lin(1,T(v0),md(-(ll)w),v0); L={u1,u2,T(u1),T(u2),J(u1)}; U={u1,u2}; Mat M=L; V p; return rref(M,9,p); };
  long np=0,nd=0; for(int w=0;w<q;w++) for(int wp=0;wp<q;wp++){ vector<V> L,U,Lp,Up; if(Lb(a,w,L,U)<5||Lb(b,wp,Lp,Up)<5){ nd++; continue; } if(middle(L,Lp,U,Up)) np++; }
  printf("q %d pair passing (w,w'): %ld (degenerate %ld)\n",q,np,nd); }
