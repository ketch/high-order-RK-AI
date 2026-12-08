// Verification of the certificates cert_<case>.txt in interval arithmetic (double precision, every operation moved outward by one unit in the last place).
// Cases a, b2, b3 (patterns IIIa, IIIb) and II0..II11 (patterns IIa, IIb, IIc). See NOTES.md, Sections 3 and 4, for the conditions.
// The program covers the whole parameter domain by its own recursion: a box is discarded if it violates one of the bounds (function outside),
// or if it lies in a leaf of the file and the dual vector of this leaf satisfies all inequalities (column >= 0, right-hand side < 0) on the box. Otherwise it is bisected.
// Each inequality is evaluated directly and with Taylor's formula of order 2 (second derivatives enclosed on the box), and the two enclosures are intersected.
// compile: g++ -O2 -std=c++17 -ffp-contract=off -o tmp/verify verify.cpp        usage: tmp/verify case certfile [point of 4 numbers + right-hand side shifts: control, see controls.py; or the word eval: enclosures at the centers of 40 leaves]
//          tmp/verify facts          (one-parameter inequalities of Section 2)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <map>
using namespace std;
const double INF=INFINITY;
static inline double dn(double a){return nextafter(a,-INF);} static inline double up(double a){return nextafter(a,INF);}
struct Fail{};
struct I{double l,h; I(double a=0):l(a),h(a){} I(double a,double b):l(a),h(b){}};
I operator+(I a,I b){return I(dn(a.l+b.l),up(a.h+b.h));}
I operator-(I a,I b){return I(dn(a.l-b.h),up(a.h-b.l));}
I operator*(I a,I b){double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h; return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
I inv(I a){ if(!(a.l>0||a.h<0)) throw Fail(); return I(dn(1/a.h),up(1/a.l)); }
I root(I a){ if(!(a.l>0)) throw Fail(); return I(dn(sqrt(a.l)),up(sqrt(a.h))); }
I meet(I a,I b){ I c(max(a.l,b.l),min(a.h,b.h)); if(!(c.l<=c.h)){puts("empty intersection: error in the program");exit(3);} return c; }
// value with gradient g and second derivatives H (H[k] for the pairs i <= j in the order 00 01 02 03 11 12 13 22 23 33)
static const int PI[10]={0,0,0,0,1,1,1,2,2,3},PJ[10]={0,1,2,3,1,2,3,2,3,3};
struct V{I v; I g[4]; I H[10]; V(double a=0):v(a){} V(I a):v(a){} };
V operator+(const V&a,const V&b){V c(a.v+b.v); for(int i=0;i<4;i++) c.g[i]=a.g[i]+b.g[i]; for(int k=0;k<10;k++) c.H[k]=a.H[k]+b.H[k]; return c;}
V operator-(const V&a,const V&b){V c(a.v-b.v); for(int i=0;i<4;i++) c.g[i]=a.g[i]-b.g[i]; for(int k=0;k<10;k++) c.H[k]=a.H[k]-b.H[k]; return c;}
V operator*(const V&a,const V&b){V c(a.v*b.v); for(int i=0;i<4;i++) c.g[i]=a.g[i]*b.v+a.v*b.g[i]; for(int k=0;k<10;k++){int i=PI[k],j=PJ[k]; c.H[k]=a.H[k]*b.v+a.v*b.H[k]+(a.g[i]*b.g[j]+a.g[j]*b.g[i]);} return c;}
// f(a): f1 = f'(a), f2 = f''(a)
V chain(const V&a,I f,I f1,I f2){V c(f); for(int i=0;i<4;i++) c.g[i]=f1*a.g[i]; for(int k=0;k<10;k++) c.H[k]=f1*a.H[k]+f2*(a.g[PI[k]]*a.g[PJ[k]]); return c;}
V inv(const V&a){I f=inv(a.v),f2=f*f; return chain(a,f,I(0)-f2,I(2)*f2*f);}
V root(const V&a){I f=root(a.v),f1=inv(I(2)*f); return chain(a,f,f1,I(0)-f1*inv(I(2)*a.v));}
V operator/(const V&a,const V&b){return a*inv(b);}
V q(int a,int b){return V(I(a)*inv(I(b)));}
struct Nodes{V x1,x2,x3,b1,b2,b3, r2[3],r3[3],v2,v3,T1,v1x;};
V J(const V&a,const V&b){return q(1,4)-(a+b)*q(1,3)+a*b*q(1,2);}                 // int_0^1 t(t-a)(t-b) dt
// x1 < x2: x1+x2 = A/D, x1 x2 = B/(5D), D = 3w^2-12w+10, A = 4w^2-15w+12, B = 6w^2-20w+15; D(x2-x1) = sqrt(R/5), R = 8w^4-72w^3+225w^2-280w+120 (identities.py)
// polynomial in w with integer coefficients c[0] + c[1]w + ..., expanded at the midpoint of the interval
I horner(const vector<I>&c,I x){ I r(0); for(int i=c.size()-1;i>=0;i--) r=r*x+c[i]; return r; }
V poly(vector<I> c,const V&w){ I m(.5*(w.v.l+w.v.h)),d=w.v-m; int n=c.size(); for(int i=0;i<n;i++) for(int k=n-2;k>=i;k--) c[k]=c[k]+m*c[k+1];
  vector<I> c1,c2; for(int i=1;i<n;i++) c1.push_back(I(i)*c[i]); for(int i=2;i<n;i++) c2.push_back(I(i*(i-1))*c[i]); return chain(w,horner(c,d),horner(c1,d),horner(c2,d)); }
Nodes quad1(const V&w){ Nodes N; V D=poly({10,-12,3},w),A=poly({12,-15,4},w),B=poly({15,-20,6},w),r=root(poly({120,-280,225,-72,8},w)*q(1,5));
  N.x1=q(2,5)*B/(A+r); N.x2=(A+r)/(V(2)*D); N.x3=inv(w);
  N.b1=J(N.x2,N.x3)/(N.x1*(N.x2-N.x1)*(N.x3-N.x1)); N.b2=V(0)-J(N.x1,N.x3)/(N.x2*(N.x2-N.x1)*(N.x3-N.x2));
  N.b3=w*w/(V(60)*D*N.x3*(N.x3-N.x1)*(N.x3-N.x2));                                  // J(x1,x2) = w^2/(60 D), identities.py
  // v = Ac^3-c^4/4 on U_0 in patterns III: v_1 = -x1^4/36, b_i v_i proportional to 1/prod(x_i-x_k); right-hand sides b_i x_i^2/2, b_i x_i^3/3, b_i (v_i + x_i^4/4) of the rows x2, x3
  V x1=N.x1,x2=N.x2,x3=N.x3,v1=V(0)-x1*x1*x1*x1*q(1,36),bv1=N.b1*v1,bv2=V(0)-bv1*(x3-x1)/(x3-x2),bv3=bv1*(x2-x1)/(x3-x2); N.v2=bv2/(N.b2*x2); N.v3=bv3/(N.b3*x3); N.v1x=V(0)-x1*x1*x1*q(1,36); N.T1=N.b1*x1*x1*q(1,2);
  N.r2[0]=N.b2*x2*x2*q(1,2); N.r2[1]=N.b2*x2*x2*x2*q(1,3); N.r2[2]=N.b2*x2*x2*x2*x2*q(1,4)+bv2; N.r3[0]=N.b3*x3*x3*q(1,2); N.r3[1]=N.b3*x3*x3*x3*q(1,3); N.r3[2]=N.b3*x3*x3*x3*x3*q(1,4)+bv3;
  return N; }
void hull(V&a,const V&b){ a.v=I(min(a.v.l,b.v.l),max(a.v.h,b.v.h)); for(int i=0;i<4;i++) a.g[i]=I(min(a.g[i].l,b.g[i].l),max(a.g[i].h,b.g[i].h)); for(int i=0;i<10;i++) a.H[i]=I(min(a.H[i].l,b.H[i].l),max(a.H[i].h,b.H[i].h)); }
// functions of w alone: hull over 100 parts of the interval (values and derivatives), stored
Nodes quad(const V&w){ static map<pair<double,double>,Nodes> M[2]; int z= w.g[0].h>0;   // z: with derivatives
  pair<double,double> key(w.v.l,w.v.h); auto it=M[z].find(key); if(it!=M[z].end()) return it->second;
  Nodes R; int n= w.v.l<w.v.h?100:1; for(int i=0;i<n;i++){ double h=w.v.h-w.v.l,a= i? w.v.l+h*i/n:w.v.l,b= i+1<n? w.v.l+h*(i+1)/n:w.v.h; V u(I(a,b)); for(int k=0;k<4;k++) u.g[k]=w.g[k]; Nodes N=quad1(u); if(!i) R=N; else { V*p=(V*)&R,*r=(V*)&N; for(size_t k=0;k<sizeof(Nodes)/sizeof(V);k++) hull(p[k],r[k]); } }
  return M[z][key]=R; }
enum{F,X1,MU,NU,X2,X3,S};
vector<double> shift;                                                             // control: added to the right-hand side
typedef vector<V> VV;
// all expressions that must be >= 0; the last one is minus the right-hand side and must be > 0
VV forms3(const string&cs,const V*p,const vector<double>&L){
  Nodes N=quad(p[0]); V x1=N.x1,x2=N.x2,x3=N.x3; V e=q(2,3)*x1,mu=x2*(V(2)+p[1])*q(1,3),nu=x2*(V(1)+p[2]*q(1,2)),k=V(1)+p[3]*q(5,4),g=e*k,th=V(2)-q(4,3)/k;
  V c[7]={e,x1,mu,nu,x2,x3,g};
  vector<int> R2,R3,Rn; if(cs=="a"){R2={F,X1,MU};R3={F,X1,MU,X2,NU};Rn={S,F,X1,MU,X2};} else if(cs=="b2"){R2={F,X1,MU,NU};R3={F,X1,MU,NU,X2};Rn={S,F,X1,MU};} else {R2={F,X1,MU,NU,X3};R3={F,X1,MU,NU};Rn={S,F,X1,MU};}
  V a0(L[0]),a1(L[1]),a2(L[2]),d0(L[3]),d1(L[4]),d2(L[5]),ka(L[6]),m0(L[7]),m1(L[8]),n0(L[9]),n1(L[10]),et(L[11]),sg(L[12]),ze(L[13]);
  V psi[6]; psi[F]=sg*e*q(1,2)*(g*g-e*e*q(1,2))-et*e*g*q(1,4); psi[X1]=sg*N.v1x; psi[X2]=sg*N.v2; psi[X3]=sg*N.v3;
  psi[MU]=V(0)-mu*(m0*q(1,2)+mu*(m1*q(1,3)+mu*sg*q(1,4))); psi[NU]=V(0)-nu*(n0*q(1,2)+nu*(n1*q(1,3)+nu*sg*q(1,4)));
  VV f; for(int j:R2) f.push_back(a0+c[j]*(a1+c[j]*(a2+c[j]*ka))+psi[j]);
  for(int j:R3) f.push_back(d0+c[j]*(d1+c[j]*(d2+c[j]*ka))+psi[j]);
  for(int j:{S,F,X1}) f.push_back(m0+c[j]*(m1+c[j]*sg));
  for(int j:Rn){ V y=n0+c[j]*(n1+c[j]*sg); if(j==S) y=y-ze*g*q(1,2); f.push_back(y); }
  f.push_back(th*(m1*(nu-e)-n1*(mu-e))+et*(nu-mu)+ze*(mu-e));
  V r=ka*(q(1,30)-N.T1*e*e*e)-psi[F]*N.T1; V al[3]={a0,a1,a2},de[3]={d0,d1,d2}; for(int i=0;i<3;i++) r=r+al[i]*N.r2[i]+de[i]*N.r3[i];
  for(size_t i=0;i<shift.size();i++) r=r+V(shift[i])*V(L[i]);
  f.push_back(V(0)-r); return f; }
vector<vector<int>> orders2(){ vector<vector<int>> O; vector<int> p={0,1,2,3}; int nm[4]={NU,X1,X2,X3};
  do{ vector<int> o={F,MU}; for(int i:p) o.push_back(nm[i]); if(find(o.begin(),o.end(),NU)<find(o.begin(),o.end(),X3)) O.push_back(o);}while(next_permutation(p.begin(),p.end())); return O; }
VV forms2(int cs,const V*p,const vector<double>&L){
  Nodes N=quad(p[0]); V e=p[1]*N.x1; V c[6]={e,N.x1,p[2]*e,N.x2*(V(1)+p[3]*q(1,2)),N.x2,N.x3}; vector<int> o=orders2()[cs]; VV f; int X[3]={X1,X2,X3}; V B[3]={N.b1,N.b2,N.b3}; V r(0);
  for(int i=0;i<3;i++){ V x=c[X[i]]; for(int j:o){ if(j==X[i]) break; f.push_back(V(L[2*i])+c[j]*(V(L[2*i+1])+c[j]*(V(L[6])+x*V(L[7])+c[j]*V(L[8])))); }
    r=r+B[i]*x*x*(V(L[2*i])*q(1,2)+x*V(L[2*i+1])*q(1,3)); }
  r=r+V(L[6])*q(1,20)+V(L[7])*q(1,24)+V(L[8])*q(1,30); for(size_t i=0;i<shift.size();i++) r=r+V(shift[i])*V(L[i]);
  f.push_back(V(0)-r); return f; }
struct Box{double l[4],h[4];}; struct Leaf{Box b; vector<double> L;};
bool is2; int c2; string cs; int npos=-1;
VV forms(const V*p,const vector<double>&L){ return is2? forms2(c2,p,L):forms3(cs,p,L); }
bool outside(const Box&b){
  if(!is2) return cs!="a" && b.l[2]>b.h[1];                                        // nu <= 3mu/2  <=>  n <= m
  try{ V w(I(b.l[0],b.h[0])); Nodes N=quad(w); I r=N.x1.v*inv(N.x2.v);             // ratio x1/x2
    I me=I(b.l[1],b.h[1])*I(b.l[2],b.h[2]);                                          // mu/x1
    if((me*r).l>1) return true;                                                      // mu <= x2
    vector<int> o=orders2()[c2]; double q1=0; bool hx2=false; for(int j:o){ if(j==NU) break; if(j==X2) hx2=true; if(j==X1) q1=max(q1,1.); if(j==MU) q1=max(q1,me.h);} 
    if(hx2) return false;
    return dn(1+b.l[3]/2) > (I(q1)*r*I(1.5)).h;                                      // nu <= (3/2) max
  }catch(Fail){return false;} }
bool valid(const Box&b,const vector<double>&L){
  if(!is2 && L[13]<0) return false;
  try{ V P[4],C[4]; I d[4]; for(int i=0;i<4;i++){ double m=.5*(b.l[i]+b.h[i]); P[i]=V(I(b.l[i],b.h[i])); P[i].g[i]=I(1); C[i]=V(m); C[i].g[i]=I(1); d[i]=I(b.l[i],b.h[i])-I(m); }
    I dd[10]; for(int k=0;k<10;k++){ dd[k]=d[PI[k]]*d[PJ[k]]; if(PI[k]==PJ[k]) dd[k]=I(0,.5)*I(dd[k].h); }      // squares: [0, h^2/2]
    VV a=forms(P,L),c=forms(C,L);
    for(size_t j=0;j<a.size();j++){ I s=c[j].v; for(int i=0;i<4;i++) s=s+c[j].g[i]*d[i]; for(int k=0;k<10;k++) s=s+a[j].H[k]*dd[k]; s=meet(s,a[j].v); if(j+1<a.size()? !(s.l>=0):!(s.l>0)) return false; }
    return true; }catch(Fail){return false;} }
double nbox=0,nval=0,nout=0,minw=1; double LO[4],HI[4]; vector<double> pt; bool kept=false;
bool cover(const Box&b,const vector<const Leaf*>&Ls){
  if(!pt.empty()){ for(int i=0;i<4;i++) if(pt[i]<b.l[i]||pt[i]>b.h[i]) return true; }
  nbox++; if(outside(b)){nout++;return true;}
  vector<const Leaf*> in; bool full=false;
  for(auto*L:Ls){ bool meetb=true,sup=true; for(int i=0;i<4;i++){ if(L->b.l[i]>=b.h[i]||L->b.h[i]<=b.l[i]) meetb=false; if(L->b.l[i]>b.l[i]||L->b.h[i]<b.h[i]) sup=false; } if(meetb) in.push_back(L); if(sup){full=true; if(valid(b,L->L)){nval++; double w=0; for(int i=0;i<4;i++) w=max(w,(b.h[i]-b.l[i])/(HI[i]-LO[i])); minw=min(minw,w); return true;}} }
  int k=0; double w=0; for(int i=0;i<4;i++){ double r=(b.h[i]-b.l[i])/(HI[i]-LO[i])*(i?1-.01*i:3); if(r>w){w=r;k=i;} }
  if(w<3e-4){ if(pt.empty()) printf("NOT COVERED: w %.6f..%.6f  %.6f..%.6f  %.6f..%.6f  %.6f..%.6f%s\n",b.l[0],b.h[0],b.l[1],b.h[1],b.l[2],b.h[2],b.l[3],b.h[3],in.empty()?" (no leaf)":""); kept=true; return false; }
  double m=.5*(b.l[k]+b.h[k]); Box c=b; c.h[k]=m; if(!cover(c,in)) return false; c=b; c.l[k]=m; return cover(c,in); }
int facts(){ // w in [0,1.1271], subdivided; x2/x3 = w x2.   Returns 0 if all hold
  // sqrt(15) < 3.8729834: 10/(5+sqrt 15) <= w0 is checked as (10/w0-5)^2 < 15
  I w0(1.1271); I t=I(10)*inv(w0)-I(5); if(!((t*t).h<15)){puts("w0 too small");return 1;}
  const int n=20000; double mg[6]={9,9,9,9,9,9};
  for(int i=0;i<n;i++){ I W(dn(1.1271*i/n),up(1.1271*(i+1)/n)); V w(W); V D=(V(3)*w-V(12))*w+V(10),S=((V(4)*w-V(15))*w+V(12))/D,P=((V(6)*w-V(20))*w+V(15))/(V(5)*D),r=root(S*S-V(4)*P); I x1=((S-r)*q(1,2)).v,x2=((S+r)*q(1,2)).v;
    mg[0]=min(mg[0],(x2-I(2.25)*x1).l);                                              // x2 > 9x1/4
    if(W.l<=.52) mg[1]=min(mg[1],(I(1)-I(2.25)*x2*W).l);                              // x3 > 9x2/4 for w <= 0.52
    if(W.h>=.52){ Nodes N=quad1(w); I x3=N.x3.v; I J12=J(N.x1,N.x2).v,J13=J(N.x1,N.x3).v,J23=J(N.x2,N.x3).v; I e18=q(1,18).v;
      mg[2]=min(mg[2],min(J12.l,min(-J13.h,J23.l)));                                  // signs: b_i > 0
      I K2=x2*x2*e18+x1*x1*x1*J23*e18*inv(x2*(I(0)-J13)),K3=x3*x3*e18-x1*x1*x1*J23*e18*inv(x3*J12),m2=q(2,3).v*x2,m3=q(2,3).v*x3;
      mg[3]=min(mg[3],((x2-m2)*(m2-x1)-K2).l);                                        // mu < x2
      I u=x2-m3; if(u.h>=0) mg[4]=min(mg[4],(K3-I(0,u.h)*m3).l);                      // a node > x2 in the row x3
    } }
  printf("smallest lower bounds: x2-9x1/4 %.4f; 1-9 w x2/4 for w<=0.52 %.4f; J12,-J13,J23 %.5f; (x2-m2)(m2-x1)-K2 %.5f; K3-(x2-m3)m3 %.5f\n",mg[0],mg[1],mg[2],mg[3],mg[4]);
  for(int i=0;i<5;i++) if(!(mg[i]>0)){puts("FAILED");return 1;} puts("ALL HOLD"); return 0; }
int main(int argc,char**argv){
  cs=argv[1]; if(cs=="facts") return facts();
  is2=cs.substr(0,2)=="II"; if(is2) c2=atoi(cs.c_str()+2); else if(cs!="a"&&cs!="b2"&&cs!="b3") return 9;
  double l3[4]={.52,0,0,0},h3[4]={1.1271,1,1,1},l2[4]={.52,0,2,0},h2[4]={1.1271,up(2./3),2.676,1}; int nd=is2?9:14;
  for(int i=0;i<4;i++){LO[i]=is2?l2[i]:l3[i];HI[i]=is2?h2[i]:h3[i];}
  vector<Leaf> A; ifstream in(argv[2]); string s; while(getline(in,s)){ istringstream z(s); Leaf L; L.L.resize(nd); for(int i=0;i<4;i++) z>>L.b.l[i]; for(int i=0;i<4;i++) z>>L.b.h[i]; for(int i=0;i<nd;i++) z>>L.L[i]; if(!z){puts("bad line");return 9;} A.push_back(L); }
  if(argc==4&&string(argv[3])=="eval"){ for(size_t k=0;k<A.size();k+=max<size_t>(1,A.size()/40)){ V C[4]; for(int i=0;i<4;i++) C[i]=V(.5*(A[k].b.l[i]+A[k].b.h[i])); for(auto&f:forms(C,A[k].L)) printf("%.17g %.17g ",f.v.l,f.v.h); puts(""); } return 0; }
  for(int i=3;i<argc;i++){ if(i<7) pt.push_back(atof(argv[i])); else shift.push_back(atof(argv[i])); }
  Box b; for(int i=0;i<4;i++){b.l[i]=LO[i];b.h[i]=HI[i];}
  vector<const Leaf*> P; for(auto&L:A) P.push_back(&L);
  bool ok=cover(b,P);
  if(!pt.empty()){ puts(kept?"KEPT":"LOST"); return kept?0:2; }
  printf("%s: leaves %zu, boxes %.0f, verified %.0f, outside the bounds %.0f, smallest relative width %.1e: %s\n",cs.c_str(),A.size(),nbox,nval,nout,minw,ok?"EXCLUDED":"NOT EXCLUDED"); return ok?0:2; }
