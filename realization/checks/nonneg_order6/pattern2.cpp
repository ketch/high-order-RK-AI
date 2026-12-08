// Patterns II of Proposition 11 (o after f, no stage of U_0 before mu) are impossible: branch and bound with the means and variances of the rows of U_0.
// Interval arithmetic: double precision, every result moved outward by one unit in the last place (sqrt is correctly rounded in IEEE arithmetic).
// Parameters: w = 1/x3 in [0,1.1271], r = eps/x1 in [0,2/3], m = mu/eps in [2,2.676], n = nu/x2 in [1,3/2]. x1+x2 = S(w), x1 x2 = P(w).
// Conditions, for each order of the stages mu, nu, x1, x2, x3 (f comes first):
//  (1) the mean 2x_i/3 of row x_i lies in the hull of the available nodes, and for the variance V_i
//        (a'-E)(E-a) <= V_i <= (max-E)(E-min),  a, a' = available nodes next to the mean E = 2x_i/3;
//  (2) x1 wJ23 (V1-x1^2/18) = x2 wJ13 (V2-x2^2/18) = M3 (w^2 V3-1/18),  wJij = w int t(t-xi)(t-xj),  M3 = int t^3(t-x1)(t-x2) = x3^2 J12 = 1/(60(3w^2-12w+10));
//  (3) nu <= (3/2) max(nodes of W before nu),  mu <= x2 <= nu.
// usage: pattern2 maxboxes [mmax]  (default 2.676; control: with a larger bound for mu/eps solutions exist)      or (control)  pattern2 maxboxes w r m n order tau2 tau3   (tau: planted right-hand sides, see pattern2_controls.py)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
using namespace std;
static const double INF=INFINITY;
static inline double dn(double a){return nextafter(a,-INF);} static inline double up(double a){return nextafter(a,INF);}
struct I{double l,h; I(double a=0){l=h=a;} I(double a,double b):l(a),h(b){}};
static inline I operator+(I a,I b){return I(dn(a.l+b.l),up(a.h+b.h));}
static inline I operator-(I a,I b){return I(dn(a.l-b.h),up(a.h-b.l));}
static inline I operator*(I a,I b){double p[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}; return I(dn(*min_element(p,p+4)),up(*max_element(p,p+4)));}
static I ipos(I a){ if(!(a.l>0)){printf("division by an interval with 0\n");exit(3);} return I(dn(1/a.h),up(1/a.l));}
static I sqr(I a){I m=a*a; if(a.l>=0||a.h<=0) return I(max(0.,dn(min(a.l*a.l,a.h*a.h))),up(max(a.l*a.l,a.h*a.h))); return I(0,m.h);}
static I meet(I a,I b){return I(max(a.l,b.l),min(a.h,b.h));}
static I q(int a,int b){double v=(double)a/b; return I(dn(v),up(v));}
static void at(double w0,I*r){ I w(w0); I D=(I(3)*w-I(12))*w+I(10),S=((I(4)*w-I(15))*w+I(12))*ipos(D),P=((I(6)*w-I(20))*w+I(15))*ipos(D)*q(1,5),d=sqr(S)-I(4)*P;
  if(!(d.l>0)){printf("discriminant\n");exit(3);} I s(dn(sqrt(d.l)),up(sqrt(d.h))); r[0]=(S-s)*I(.5); r[1]=(S+s)*I(.5); r[2]=D; }
enum{EPS,MU,NU,X1,X2,X3};
static double tau2=0,tau3=0;
static bool excl(const double*lo,const double*hi,const vector<int>&ord){
  I w(lo[0],hi[0]),r(lo[1],hi[1]),m(lo[2],hi[2]),n(lo[3],hi[3]);
  // x1, x2 and D = 3w^2-12w+10 decrease with w (lemma6_sturm.py): evaluate at the two ends
  I A[3],Z[3]; at(w.l,A); at(w.h,Z); I x1(Z[0].l,A[0].h),x2(Z[1].l,A[1].h),D(Z[2].l,A[2].h);
  if(x1.l>x1.h) return true;
  I eps=r*x1,mu=m*eps,nu=n*x2; x2.h=min(x2.h,nu.h);
  if(mu.l>x2.h) return true;
  I v[6]={eps,mu,nu,x1,x2,I(0)}; I vw[6]; for(int k=0;k<5;k++) vw[k]=v[k]*w; vw[X3]=I(1);       // w times the node
  { double mx=0; for(int k:ord){ if(k==NU) break; mx = k==X3? INF : max(mx,v[k].h);} if(mx<INF && (nu-q(3,2)*I(0,mx)).l>0) return true; }
  I T(-INF,INF);
  for(int i=0;i<3;i++){ // row x1, x2 in true size, row x3 times w
    I E= i==0? q(2,3)*x1 : i==1? q(2,3)*x2 : q(2,3); double U=INF,Dn=INF,mx=-INF,mn=INF;
    for(int k:ord){ if(k==X1+i) break; I d;   // d = node - E
      if(i<2){ if(k==X3){ // x3 = 1/w >= x2 > E, possibly unbounded
            double dl=max(0., w.h>0? dn(dn(1/w.h)-E.h):INF); U=min(U,dl); mx= w.l>0? max(mx,up(up(1/w.l)-E.l)):INF; continue; }
          d=v[k]-E; if(i==1&&k==NU) d.l=max(d.l,(x2*q(1,3)).l); if(i==0&&k==EPS) d=x1*(r-q(2,3)); if(i==0&&k==MU) d=x1*(r*m-q(2,3)); if(i==0&&k==X2) d.l=max(d.l,(x1*q(5,4)).l); }   // x2 > 9x1/4
      else d=vw[k]-E;
      if(d.h>=0) U=min(U,max(0.,d.l)); if(d.l<=0) Dn=min(Dn,max(0.,-d.h)); mx=max(mx,d.h); mn=min(mn,d.l); }
    if(mx<0||mn>0) return true;                                            // the mean is not in the hull
    double vl=(U==INF||Dn==INF)?0:max(0.,dn(U*Dn)), vh= mx==INF? (mn==0?INF:INF) : up(mx*(-mn));
    I t;
    if(i==2) { I M3=ipos(I(60)*D); t=M3*(I(vl,vh)-q(1,18))-I(tau3); }
    else { I y= i==0? x2:x1; I wJ=w*q(1,4)-(I(1)+w*y)*q(1,3)+y*q(1,2); I c=(i==0?x1:x2)*wJ, s=sqr(i==0?x1:x2)*q(1,18);
      if(i==0) c.l=max(c.l,0.); else c.h=min(c.h,0.);                        // wJ23 > 0 > wJ13
      if(vh==INF){ I a=c*(I(vl)-s); t= i==0? I(a.l,INF):I(-INF,a.h);} else t=c*(I(vl,vh)-s);
      if(i==1) t=t-I(tau2); }
    T=meet(T,t); if(T.l>T.h) return true; }
  return false;
}
int main(int argc,char**argv){
  double maxn=atof(argv[1]); vector<vector<int>> O; vector<int> p={MU,NU,X1,X2,X3};
  do{ auto at=[&](int k){return find(p.begin(),p.end(),k)-p.begin();}; if(at(MU)!=0||at(NU)>at(X3)) continue; vector<int> o={EPS}; o.insert(o.end(),p.begin(),p.end()); O.push_back(o);}while(next_permutation(p.begin(),p.end()));
  const char*nm[6]={"f","mu","nu","x1","x2","x3"}; double L0[4]={0,0,2,1},H0[4]={1.1271,.66666666666666674,2.676,1.5}; bool plant=argc>=9; double pt[4]; int only=-1;
  if(argc==3) H0[2]=atof(argv[2]);
  if(plant){ for(int k=0;k<4;k++) pt[k]=atof(argv[2+k]); only=atoi(argv[6]); tau2=atof(argv[7]); tau3=atof(argv[8]); } else printf("%zu orders\n",O.size());
  bool all=true; double tot=0; struct B{double l[4],h[4];};
  for(size_t c=0;c<O.size();c++){ if(only>=0&&(int)c!=only) continue; vector<B> st(1); for(int k=0;k<4;k++){st[0].l[k]=L0[k];st[0].h[k]=H0[k];} double cnt=0,wmin=9; bool fin=true,found=false;
    while(!st.empty()){ B b=st.back(); st.pop_back(); if(plant){bool in=true; for(int k=0;k<4;k++) if(pt[k]<b.l[k]-1e-13||pt[k]>b.h[k]+1e-13) in=false; if(!in) continue;}
      if(++cnt>maxn){fin=false; printf("left near w %.5f r %.5f m %.5f n %.5f  ",b.l[0],b.l[1],b.l[2],b.l[3]); break;}
      if(excl(b.l,b.h,O[c])) continue; int k=0; double wd=0; static const double sc[4]={2,2,.6,1}; for(int i=0;i<4;i++) if((b.h[i]-b.l[i])*sc[i]>wd){wd=(b.h[i]-b.l[i])*sc[i];k=i;} wmin=min(wmin,wd);
      if(wd<1e-7){found=true; if(plant) break; fin=false; printf("point left at w %.5f r %.5f m %.5f n %.5f  ",b.l[0],b.l[1],b.l[2],b.l[3]); break;}
      double mid=.5*(b.l[k]+b.h[k]); B b2=b; b.h[k]=mid; b2.l[k]=mid; st.push_back(b); st.push_back(b2); }
    if(plant){puts(found?"KEPT":"LOST"); return !found;}
    for(int k:O[c]) printf("%s ",nm[k]); printf(" %s boxes %.0f smallest width %.1e\n",fin?"EXCLUDED":"NOT EXCLUDED",cnt,wmin); fflush(stdout); tot+=cnt; all=all&&fin; }
  printf("%s, boxes %.0f\n",all?"ALL EXCLUDED":"NOT ALL EXCLUDED",tot); return all?0:2;
}
