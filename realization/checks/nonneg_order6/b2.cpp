// Case (B2) of the order-6 notes, independent branch and bound in the four nodes x1 <= x2 <= x3 <= x4 (no chart, no elimination).
// Interval arithmetic: double precision, every result moved outward by one unit in the last place.
//
// Statement to be refuted. Four nodes in [0,1], weights b_i > 0 (i=1..4), b_0 >= 0 at node 0, exact for degree 5. With
//   J_i = int t prod_{k!=i}(t-x_k),  Pi_i = prod_{k!=i}(x_i-x_k),  w_i = b_i x_i = J_i/Pi_i:
//   (a) int t pi = 0, i.e. x_i J_i = N_i := int t^2 prod_{k!=i}(t-x_k) for each i; (-1)^i J_i > 0; int pi >= 0;
//   (b) x_i J_i (E_i-2x_i/3) = Lam for all i; E_i in the hull of the available nodes; E_i >= x_i/2;
//   (c) sum_i b_i v_i = 0 and sum_i b_i x_i v_i = 0, v_i = (x_i^2/2)(Q_i-x_i^2/2), Q_i = second moment of the row:
//       Q_i >= (a+a')E_i-aa' for neighbors a, a' among the available nodes, Q_i >= E_i^2, and Q_i <= (a+a')E_i-aa' for the extreme ones.
//   Available nodes: p: {e}; q: {e,p}; r: {e,p,q}; l: {e,p,q,r}. Either c_l = x4 = 1 and e in {p,q,r}, or e = c_l.
// Control: (c) may be replaced by sum b_i v_i = tau0, sum b_i x_i v_i = tau1 (command line), so that a planted solution exists.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
#include <cassert>
using namespace std;
static const double INF=INFINITY;
static inline double dn(double a){return nextafter(a,-INF);} static inline double up(double a){return nextafter(a,INF);}
struct I{double l,h; I(double a=0){l=h=a;} I(double a,double b):l(a),h(b){}};
static inline I operator+(I a,I b){return I(dn(a.l+b.l),up(a.h+b.h));}
static inline I operator-(I a,I b){return I(dn(a.l-b.h),up(a.h-b.l));}
static inline I operator*(I a,I b){
  double p[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}; double lo=INF,hi=-INF;
  for(double v:p){ if(std::isnan(v)) return I(-INF,INF); lo=min(lo,v); hi=max(hi,v);} return I(dn(lo),up(hi));}
static inline I inv(I a){ if(a.l<=0&&a.h>=0){ if(a.l==0&&a.h>0) return I(dn(1/a.h),INF); if(a.h==0&&a.l<0) return I(-INF,up(1/a.l)); return I(-INF,INF);} return I(dn(1/a.h),up(1/a.l));}
static inline I sqr(I a){double p=a.l*a.l,q=a.h*a.h; if(a.l<=0&&a.h>=0) return I(0,up(max(p,q))); return I(max(0.,dn(min(p,q))),up(max(p,q)));}
static inline I meet(I a,I b){return I(max(a.l,b.l),min(a.h,b.h));}
static inline bool empty(I a){return a.l>a.h;}
static I frac(int a,int b){double v=(double)a/b; return I(dn(v),up(v));}
static I F[10]; static I T23,T13,H;   // F[k] = 1/k
// int t^k (t-a)(t-b)(t-c) at a point
static I cub(double a,double b,double c,int k){ I A(a),B(b),C(c); return F[k+4]-(A+B+C)*F[k+3]+(A*B+A*C+B*C)*F[k+2]-A*B*C*F[k+1]; }
struct Box{I x[4];};
static double TAU0=0,TAU1=0; static bool USEC=true;
struct Case{int perm[4]; int e; bool last1; vector<int> av[4];};
static long why[8];
// returns true if the box contains no solution; otherwise contracts it
static bool excl(Box&B,const Case&c){
  I*x=B.x; I J[4],w[4],E[4],Q[4];
  for(int rep=0;rep<2;rep++){
    for(int i=1;i<4;i++) x[i].l=max(x[i].l,x[i-1].l);
    for(int i=2;i>=0;i--) x[i].h=min(x[i].h,x[i+1].h);
    for(int i=0;i<4;i++) if(empty(x[i])){why[0]++;return true;}
    for(int i=0;i<4;i++){           // J_i, N_i/J_i: extreme values at the corners (affine, linear-fractional in each variable)
      int o[3],m=0; for(int k=0;k<4;k++) if(k!=i) o[m++]=k;
      I R(INF,-INF),Z(INF,-INF); bool sg=true;
      for(int s=0;s<8;s++){ double a=s&1?x[o[0]].h:x[o[0]].l,b=s&2?x[o[1]].h:x[o[1]].l,d=s&4?x[o[2]].h:x[o[2]].l; I v=cub(a,b,d,1);
        R.l=min(R.l,v.l); R.h=max(R.h,v.h); if(v.l<=0&&v.h>=0) sg=false; else {I z=cub(a,b,d,2)*inv(v); Z.l=min(Z.l,z.l); Z.h=max(Z.h,z.h);} }
      if(R.l<=0&&R.h>=0) sg=false;
      if(i%2==1){ if(R.h<=0){why[1]++;return true;} R.l=max(R.l,0.);} else { if(R.l>=0){why[1]++;return true;} R.h=min(R.h,0.);}
      if(sg){ x[i]=meet(x[i],Z); if(empty(x[i])){why[2]++;return true;} }
      J[i]=R;
    }
  }
  { double hi=-INF; for(int s=0;s<16;s++){ double v[4]; for(int k=0;k<4;k++) v[k]=s>>k&1?x[k].h:x[k].l; I z=cub(v[0],v[1],v[2],1)-I(v[3])*cub(v[0],v[1],v[2],0); hi=max(hi,z.h);} if(hi<0){why[3]++;return true;} }
  // (b)
  I Lam(-INF,0); I xJ[4],dE[4];
  for(int i=0;i<4;i++){ xJ[i]=x[i]*J[i]; if(i%2) xJ[i].l=max(xJ[i].l,0.); else xJ[i].h=min(xJ[i].h,0.);
    int a=c.av[i].front(),b=c.av[i].back();
    I lo= a==i? x[i]*T13 : x[a]-T23*x[i], hi= b==i? x[i]*T13 : x[b]-T23*x[i];
    I d(max(lo.l,(I(0)-x[i]*F[6]).l),hi.h);                                  // E_i-2x_i/3, also >= -x_i/6
    if(i%2) d.h=min(d.h,0.); else d.l=max(d.l,0.);                            // Lam <= 0
    if(empty(d)){why[4]++;return true;} dE[i]=d; Lam=meet(Lam,xJ[i]*d); if(empty(Lam)){why[4]++;return true;} }
  for(int rep=0;rep<2;rep++) for(int i=0;i<4;i++){ I d=dE[i]; I iv=inv(xJ[i]); I z=Lam*iv; d=meet(d,z); if(empty(d)){why[5]++;return true;} dE[i]=d; Lam=meet(Lam,xJ[i]*d); if(empty(Lam)){why[5]++;return true;} }
  if(!USEC) return false;
  // (c)
  for(int i=0;i<4;i++){ E[i]=T23*x[i]+dE[i]; if(c.av[i].size()==1) E[i]=meet(E[i],x[c.av[i][0]]); if(empty(E[i])){why[5]++;return true;}
    I P(1); for(int k=0;k<4;k++) if(k!=i){ I d= k<i? x[i]-x[k]: x[k]-x[i]; d.l=max(d.l,0.); P=P*d; } P.l=max(P.l,0.);   // |Pi_i|
    I aJ= i%2? J[i]: I(-J[i].h,-J[i].l); w[i]=meet(aJ*inv(P),I(0,.5)); if(empty(w[i])){why[6]++;return true;}
    if(c.av[i].size()==1) Q[i]=sqr(x[c.av[i][0]]);
    else { Q[i]=sqr(E[i]); Q[i].h=1; auto&a=c.av[i];
      // (a+a')E-aa' = E^2-(E-a)(E-a'); both forms are used
      for(size_t k=0;k+1<a.size();k++){ I u=x[a[k]],v=x[a[k+1]]; Q[i].l=max(Q[i].l,((u+v)*E[i]-u*v).l); Q[i].l=max(Q[i].l,(sqr(E[i])-(E[i]-u)*(E[i]-v)).l); }
      I u=x[a.front()],v=x[a.back()]; Q[i].h=min(Q[i].h,((u+v)*E[i]-u*v).h); Q[i].h=min(Q[i].h,(sqr(E[i])-(E[i]-u)*(E[i]-v)).h);
      if(empty(Q[i])){why[6]++;return true;} } }
  // linear relations sum w_i x_i^j = 1/(j+2) tighten w
  for(int rep=0;rep<2;rep++) for(int j=0;j<2;j++) for(int i=0;i<4;i++){ I s=F[j+2]; for(int k=0;k<4;k++) if(k!=i) s=s-(j?w[k]*x[k]:w[k]); if(j) s=s*inv(x[i]); w[i]=meet(w[i],s); if(empty(w[i])){why[6]++;return true;} }
  I t[4]; for(int i=0;i<4;i++) t[i]=w[i]*x[i]*(Q[i]-sqr(x[i])*H)*H;            // b_i v_i
  for(int K=-1;K<4;K++){ I s= K<0? I(0)-I(TAU0) : I(0)-(x[K]*I(TAU0)-I(TAU1)); 
    for(int i=0;i<4;i++) if(i!=K){ if(K<0) s=s+t[i]; else { I d=x[K]-x[i]; if(i<K) d.l=max(d.l,0.); else d.h=min(d.h,0.); s=s+t[i]*d; } }
    if(s.l>0||s.h<0){why[7]++;return true;} }
  return false;
}
int main(int argc,char**argv){
  // usage: b2 maxboxes [tau0 tau1 [x1 x2 x3 x4 caseindex]]      (or: b2 maxboxes noc   to drop (c))
  double maxn=atof(argv[1]); double pt[4]; bool plant=false; int only=-1;
  if(argc==3&&string(argv[2])=="noc") USEC=false; else if(argc>=4){TAU0=atof(argv[2]);TAU1=atof(argv[3]);}
  if(argc>=9){plant=true; for(int k=0;k<4;k++) pt[k]=atof(argv[4+k]); only=atoi(argv[8]);}
  for(int k=1;k<10;k++) F[k]=frac(1,k); T23=frac(2,3); T13=frac(1,3); H=I(.5);
  vector<Case> cs; int pr[4]={0,1,2,3};
  do{ for(int e=0;e<4;e++){ bool isl=(e==pr[3]); if(!isl&&pr[3]!=3) continue; Case c; copy(pr,pr+4,c.perm); c.e=e; c.last1=!isl; vector<int> a={e};
      for(int k=0;k<4;k++){ vector<int> s=a; sort(s.begin(),s.end()); s.erase(unique(s.begin(),s.end()),s.end()); c.av[pr[k]]=s; a.push_back(pr[k]); } cs.push_back(c);} }while(next_permutation(pr,pr+4));
  if(!plant) printf("%zu cases\n",cs.size()); bool all=true; double total=0;
  for(size_t ci=0;ci<cs.size();ci++){ if(only>=0&&(int)ci!=only) continue; const Case&c=cs[ci]; Box B; for(int k=0;k<4;k++) B.x[k]=I(0,1); if(c.last1) B.x[3]=I(1,1);
    fill(why,why+8,0); vector<Box> st={B}; double n=0; double wmin=1; bool fin=true, found=false; vector<Box> left;
    while(!st.empty()){ Box b=st.back(); st.pop_back(); n++; if(n>maxn){fin=false;break;}
      bool has=plant; if(plant) for(int k=0;k<4;k++) if(pt[k]<b.x[k].l-1e-13||pt[k]>b.x[k].h+1e-13) has=false;
      if(plant&&!has) continue;                                            // planted test: follow only the boxes that contain the planted point
      if(excl(b,c)){ continue; }
      int k=0; double wd=0; for(int i=0;i<4;i++) if(b.x[i].h-b.x[i].l>wd){wd=b.x[i].h-b.x[i].l;k=i;} wmin=min(wmin,wd);
      if(wd<(plant?1e-7:1e-9)){ left.push_back(b); found=true; if(!plant){fin=false;break;} continue; }
      double m=.5*(b.x[k].l+b.x[k].h); Box b2=b; b.x[k].h=m; b2.x[k].l=m; st.push_back(b); st.push_back(b2); }
    if(plant){ printf("%s\n",found?"KEPT":"LOST"); return found?0:1; }
    total+=n; all=all&&fin;
    printf("order %d%d%d%d e=x%d %s %s boxes %.0f smallest width %.1e",c.perm[0]+1,c.perm[1]+1,c.perm[2]+1,c.perm[3]+1,c.e+1,c.last1?"c_l=1":"e=c_l",fin?"EXCLUDED":"NOT EXCLUDED",n,wmin);
    if(!left.empty()) printf(" box left at %.6f %.6f %.6f %.6f",left[0].x[0].l,left[0].x[1].l,left[0].x[2].l,left[0].x[3].l);
    printf("\n"); fflush(stdout); }
  printf("%s total boxes %.0f\n",all?"ALL CASES EXCLUDED":"SOME CASES NOT EXCLUDED",total); return all?0:2;
}
