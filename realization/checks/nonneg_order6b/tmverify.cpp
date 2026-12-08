// Independent verification of dual certificates for patterns IIIa (case a) and IIIb (cases b2, b3).
// All arithmetic is in integers (unit 2^-50, products in 128 bits). An expression on a box is a Taylor model: a polynomial of degree 2 in
// y0..y3 in [-1,1] (w, m, n, t scaled to the box) plus a remainder radius that contains truncation and rounding. No floating-point operation enters a verdict.
// Two formulations ("systems"):  own: 13 conditions, polynomial in mu, nu, g (no Y, no theta);  notes: the 14 conditions as written in NOTES.md of order6b.
// usage: tmverify system case leaves.txt [maxdepth] [first] [step]      each leaf: 4 lower ends, 4 upper ends, multipliers (decimal); the whole leaf is verified
//        tmverify system case leaves.txt eval                           range (center value, linear part, ..) of each form, for tests
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <map>
#include <algorithm>
using namespace std;
typedef int64_t L; typedef __int128 LL;
const int Q=50; const L ONE=L(1)<<Q;
struct Fail{};
// entries are at most 2^59 (value 512), so that sums of products stay below 2^127
static inline L chk(LL a){ const LL m=LL(1)<<59; if(a>m||a<-m){ fprintf(stderr,"overflow\n"); exit(9);} return (L)a; }
static inline LL ab(LL a){return a<0?-a:a;}
static inline LL cdiv(LL a,LL b){ return (a+b-1)/b; }                 // a >= 0, b > 0: rounded up
static inline LL cshift(LL a){ return (a+(LL(1)<<Q)-1)>>Q; }          // a >= 0
static inline LL fshift(LL a){ return a>>Q; }                         // floor, error in [0,1)
static int QI[4][4];
struct T{ L c[15]; L r; T(){for(L&x:c)x=0;r=0;} };
T con(L a){T t;t.c[0]=a;return t;}
T rat(L p,L q){ T t; LL n=LL(p)*ONE; LL f=n/q; t.c[0]=chk(f); t.r=(f*q==n)?0:1; return t; }
T operator+(const T&a,const T&b){T c;for(int i=0;i<15;i++)c.c[i]=chk(LL(a.c[i])+b.c[i]);c.r=chk(LL(a.r)+b.r);return c;}
T operator-(const T&a,const T&b){T c;for(int i=0;i<15;i++)c.c[i]=chk(LL(a.c[i])-b.c[i]);c.r=chk(LL(a.r)+b.r);return c;}
LL s1(const T&a){LL s=0;for(int i=1;i<5;i++)s+=ab(a.c[i]);return s;}
LL s2(const T&a){LL s=0;for(int i=5;i<15;i++)s+=ab(a.c[i]);return s;}
LL mag(const T&a){return ab(a.c[0])+s1(a)+s2(a)+a.r;}                 // bound for |a|
T operator*(const T&a,const T&b){ LL d[15]; T c; d[0]=LL(a.c[0])*b.c[0]; for(int i=1;i<15;i++) d[i]=LL(a.c[0])*b.c[i]+LL(a.c[i])*b.c[0];
  for(int i=0;i<4;i++)for(int j=0;j<4;j++) d[QI[i][j]]+=LL(a.c[1+i])*b.c[1+j];
  for(int i=0;i<15;i++) c.c[i]=chk(fshift(d[i]));
  LL a1=s1(a),a2=s2(a),b1=s1(b),b2=s2(b),pa=ab(a.c[0])+a1+a2,pb=ab(b.c[0])+b1+b2;
  LL r=cshift(a1*b2)+cshift(a2*b1)+cshift(a2*b2)+cshift(pa*b.r)+cshift(pb*a.r)+cshift(LL(a.r)*b.r)+15; c.r=chk(r); return c; }
T scal(L k,const T&a){ T c; for(int i=0;i<15;i++)c.c[i]=chk(fshift(LL(k)*a.c[i])); c.r=chk(cshift(ab(k)*LL(a.r))+15); return c; }
// lower bound: each pair l*y+d*y^2 is minimized exactly over [-1,1], mixed terms by their absolute values
LL low(const T&a){ LL s=a.c[0]; for(int i=0;i<4;i++){ LL l=ab(a.c[1+i]),d=a.c[QI[i][i]]; if(d>0&&l<2*d) s-=cdiv(l*l,4*d); else s+=d-l; for(int j=i+1;j<4;j++) s-=ab(a.c[QI[i][j]]); } return s-a.r; }
// Functions of w alone: Taylor models of degree N1 in y0, converted to degree 2 at the end (the higher coefficients go into the remainder).
const int N1=12; struct U{ L c[N1+1]; L r; U(){for(L&x:c)x=0;r=0;} };
U ucon(L a){U t;t.c[0]=a;return t;}
U urat(L p,L q){U t;T k=rat(p,q);t.c[0]=k.c[0];t.r=k.r;return t;}
U operator+(const U&a,const U&b){U c;for(int i=0;i<=N1;i++)c.c[i]=chk(LL(a.c[i])+b.c[i]);c.r=chk(LL(a.r)+b.r);return c;}
U operator-(const U&a,const U&b){U c;for(int i=0;i<=N1;i++)c.c[i]=chk(LL(a.c[i])-b.c[i]);c.r=chk(LL(a.r)+b.r);return c;}
LL pmag(const U&a){LL s=0;for(int i=0;i<=N1;i++)s+=ab(a.c[i]);return s;}
LL mag(const U&a){return pmag(a)+a.r;}
U operator*(const U&a,const U&b){ U c; LL tr=0; for(int k=0;k<=2*N1;k++){ LL d=0; for(int i=max(0,k-N1);i<=min(k,N1);i++){ LL p=LL(a.c[i])*b.c[k-i]; if(k<=N1) d+=p; else tr+=cshift(ab(p)); } if(k<=N1) c.c[k]=chk(fshift(d)); }
  c.r=chk(tr+cshift(pmag(a)*b.r)+cshift(pmag(b)*a.r)+cshift(LL(a.r)*b.r)+N1+1); return c; }
// 1/a and sqrt(a): any polynomial p may be used (here from Newton steps); the error is bounded afterwards
U inv(const U&a){ if(a.c[0]==0) throw Fail(); U p=ucon(chk((LL(1)<<(2*Q))/a.c[0])); for(int i=0;i<5;i++){ p=p*(ucon(2*ONE)-a*p); p.r=0; }
  LL rho=mag(a*p-ucon(ONE)); if(rho>=ONE/2) throw Fail(); p.r=chk(cdiv(mag(p)*rho,ONE-rho)+1); return p; }                       // 1/a = p/(1+q), |q| <= rho: |1/a-p| <= |p| rho/(1-rho)
U root(const U&a){ LL rest=mag(a)-ab(a.c[0]); if(a.c[0]<=rest) throw Fail(); U p=ucon((L)llround(sqrt(ldexp((double)a.c[0],-Q))*(double)ONE)); for(int i=0;i<5;i++){ p=urat(1,2)*(p+a*inv(p)); p.r=0; }
  LL pm=2*LL(p.c[0])-pmag(p); if(pm<=0) throw Fail(); p.r=chk(cdiv(mag(a-p*p)<<Q,pm)+1); return p; }                               // |sqrt a - p| = |a-p^2|/(sqrt a+p) <= |a-p^2|/min p
U operator/(const U&a,const U&b){return a*inv(b);}
T low2(const U&a){ T t; t.c[0]=a.c[0]; t.c[1]=a.c[1]; t.c[QI[0][0]]=a.c[2]; LL r=a.r; for(int i=3;i<=N1;i++) r+=ab(a.c[i]); t.r=chk(r); return t; }
T inv(const T&a){ if(a.c[0]==0) throw Fail(); LL p0=((LL(1)<<(2*Q))/a.c[0]); T e=scal(chk(p0),a)-con(ONE); e.c[0]=0; e.r=0; T p=con(ONE)-e+e*e; p.r=0; p=scal(chk(p0),p); p.r=0;
  T q=a*p-con(ONE); LL rho=mag(q); if(rho>=ONE/2) throw Fail(); p.r=chk(cdiv(mag(p)*rho,ONE-rho)+1); return p; }
struct Box{L l[4],h[4];};
T var(const Box&b,int i){ T t; LL s=LL(b.l[i])+b.h[i],d=LL(b.h[i])-b.l[i]; t.c[0]=chk(s>>1); t.c[1+i]=chk((d+1)>>1); t.r=1; return t; }   // contains [l,h]
U J(const U&a,const U&b){return urat(1,4)-urat(1,3)*(a+b)+urat(1,2)*a*b;}
struct W{ T x1,x2,x3,e, rx[2][3], tail[3], T1; };                     // functions of w;  tail = v_i/x_i
const W& wf(const Box&b){ static map<pair<L,L>,W> M; auto k=make_pair(b.l[0],b.h[0]); auto it=M.find(k); if(it!=M.end()) return it->second;
  W N; T w0=var(b,0); U w; w.c[0]=w0.c[0]; w.c[1]=w0.c[1]; w.r=w0.r; U w2=w*w; auto i=[](int n){return urat(n,1);};
  U D=i(3)*w2-i(12)*w+i(10), S=(i(4)*w2-i(15)*w+i(12))/D, P=(i(6)*w2-i(20)*w+i(15))/(i(5)*D), q=root(S*S-i(4)*P);
  U x1=urat(1,2)*(S-q), x2=urat(1,2)*(S+q), x3=inv(w), O;
  U J23=J(x2,x3),J13=J(x1,x3),J12=w2/(i(60)*D), d21=x2-x1,d31=x3-x1,d32=x3-x2;      // b_i x_i Pi_i = J_jk;  J12 = w^2/(60D) by facts.py (the direct formula cancels)
  U bx1=J23/(d21*d31), bx2=O-J13/(d21*d32), bx3=J12/(d31*d32);                         // b_i x_i
  U r=O-urat(1,36)*x1*x1*x1*J23, bv2=O-r/(d21*d32), bv3=r/(d31*d32);                   // r = b_1 v_1 Pi_1 = b_i v_i Pi_i;  b_i v_i
  N.x1=low2(x1); N.x2=low2(x2); N.x3=low2(x3); N.e=low2(urat(2,3)*x1);
  N.rx[0][0]=low2(urat(1,2)*bx2*x2); N.rx[0][1]=low2(urat(1,3)*bx2*x2*x2); N.rx[0][2]=low2(urat(1,4)*bx2*x2*x2*x2+bv2);
  N.rx[1][0]=low2(urat(1,2)*bx3*x3); N.rx[1][1]=low2(urat(1,3)*bx3*x3*x3); N.rx[1][2]=low2(urat(1,4)*bx3*x3*x3*x3+bv3);
  N.tail[0]=low2(O-urat(1,36)*x1*x1*x1); N.tail[1]=low2(r/J13); N.tail[2]=low2(i(60)*r*D*x3*x3); N.T1=low2(urat(1,2)*bx1*x1);      // v_i/x_i = r/(Pi_i b_i x_i) = r/J_jk
  return M[k]=N; }
enum{F,X1,MU,NU,X2,X3,SS}; string cs; int sys; vector<int> R2,R3,Rn,Rm={SS,F,X1}; vector<L> shift;
typedef vector<L> VL;
void forms(const Box&b,const VL&A,vector<T>&f){ const W&N=wf(b); const T&e=N.e,&x1=N.x1,&x2=N.x2;
  T mu=rat(1,3)*x2*(rat(2,1)+var(b,1)), nu=x2*(rat(1,1)+rat(1,2)*var(b,2)), g=e*(rat(1,1)+rat(5,4)*var(b,3));
  const T c[7]={e,x1,mu,nu,x2,N.x3,g}; T c2[7],c3[7]; for(int i=0;i<7;i++){c2[i]=c[i]*c[i];c3[i]=c2[i]*c[i];}
  f.clear(); T psi[6]; T rhs; auto a=[&](int i){return con(A[i]);};
  T vf=rat(1,2)*e*(c2[SS]-rat(1,2)*c2[F]);
  if(sys==0){ // rows: 0-2 x2 | 3-5 x3 | 6 B c^3 | 7 mu | 8 nu | 9 beta u | 10 beta (C-x2) u | 11 beta v | 12 (mu-eps) eps B_f/4 - (nu-mu) Z_nu,S/2 <= 0
    T uf=e*(rat(1,2)*g-rat(1,3)*e), km=a(9)+scal(A[10],mu-x2), kn=a(9)+scal(A[10],nu-x2), kf=a(9)+scal(A[10],e-x2);
    psi[F]=kf*uf+scal(A[11],vf)+scal(A[12],rat(1,4)*(mu-e)*e); psi[X1]=scal(A[11],N.tail[0]); psi[X2]=scal(A[11],N.tail[1]); psi[X3]=scal(A[11],N.tail[2]);
    psi[MU]=con(0)-scal(A[7],rat(1,2)*mu)-rat(1,3)*c2[MU]*km-scal(A[11],rat(1,4)*c3[MU]);
    psi[NU]=con(0)-scal(A[8],rat(1,2)*nu)-rat(1,3)*c2[NU]*kn-scal(A[11],rat(1,4)*c3[NU]);
    for(int j:Rm) f.push_back(a(7)+c[j]*km+scal(A[11],c2[j]));
    for(int j:Rn){ T y=a(8)+c[j]*kn+scal(A[11],c2[j]); if(j==SS) y=y-scal(A[12],rat(1,2)*(nu-mu)); f.push_back(y); }
  } else { // the rows of NOTES.md: 0-2 | 3-5 | 6 | 7,8 mu (moments 0,1) | 9,10 nu | 11 (4.) | 12 (5.) | 13 (6.)
    T th=rat(2,1)-rat(4,3)*inv(rat(1,1)+rat(5,4)*var(b,3));
    psi[F]=scal(A[12],vf)-scal(A[11],rat(1,4)*e*g); psi[X1]=scal(A[12],N.tail[0]); psi[X2]=scal(A[12],N.tail[1]); psi[X3]=scal(A[12],N.tail[2]);
    psi[MU]=con(0)-scal(A[7],rat(1,2)*mu)-scal(A[8],rat(1,3)*c2[MU])-scal(A[12],rat(1,4)*c3[MU]);
    psi[NU]=con(0)-scal(A[9],rat(1,2)*nu)-scal(A[10],rat(1,3)*c2[NU])-scal(A[12],rat(1,4)*c3[NU]);
    for(int j:Rm) f.push_back(a(7)+scal(A[8],c[j])+scal(A[12],c2[j]));
    for(int j:Rn){ T y=a(9)+scal(A[10],c[j])+scal(A[12],c2[j]); if(j==SS) y=y-scal(A[13],rat(1,2)*g); f.push_back(y); }
    f.push_back(th*(scal(A[8],nu-e)-scal(A[10],mu-e))+scal(A[11],nu-mu)+scal(A[13],mu-e));
  }
  for(int j:R2) f.push_back(a(0)+scal(A[1],c[j])+scal(A[2],c2[j])+scal(A[6],c3[j])+psi[j]);
  for(int j:R3) f.push_back(a(3)+scal(A[4],c[j])+scal(A[5],c2[j])+scal(A[6],c3[j])+psi[j]);
  for(int i=0;i<3;i++) rhs=rhs+scal(A[i],N.rx[0][i])+scal(A[3+i],N.rx[1][i]);
  rhs=rhs+scal(A[6],rat(1,30)-N.T1*c3[F])-N.T1*psi[F];
  for(size_t i=0;i<shift.size();i++) rhs=rhs+scal(A[i],con(shift[i]));
  f.push_back(con(0)-rhs); }                                          // all f >= 0 and the last one > 0: no solution
long nb=0,nv=0,no=0; int deep=0; long double margin=1e9; long double norm;
bool check(const Box&b,const VL&A,int depth,int maxd){ nb++; deep=max(deep,depth);
  if(cs!="a"&&b.l[2]>=b.h[1]){no++;return true;}                       // IIIb: n < m
  bool ok=true; LL mr=0; try{ vector<T> f; forms(b,A,f); for(size_t i=0;i<f.size()&&ok;i++){ LL l=low(f[i]); if(i+1<f.size()? l<0:l<=0) ok=false; mr=l; } }catch(Fail){ok=false;}
  if(ok){ nv++; margin=min(margin,(long double)mr/norm); return true; }
  if(depth>=maxd) return false;
  int k=0; double w=0; const double wt[4]={3,.9,1.1,.5}; for(int i=0;i<4;i++){ double r=double(b.h[i]-b.l[i])*wt[i]; if(r>w){w=r;k=i;} }
  L m=b.l[k]+(b.h[k]-b.l[k])/2; Box c=b; c.h[k]=m; if(!check(c,A,depth+1,maxd)) return false; c=b; c.l[k]=m; return check(c,A,depth+1,maxd); }
int main(int argc,char**argv){ int k=5; for(int i=0;i<4;i++)for(int j=i;j<4;j++)QI[i][j]=QI[j][i]=k++;
  if(argc<4) return 9; sys=string(argv[1])=="notes"; cs=argv[2]; int nd=sys?14:13;
  if(cs=="a"){R2={F,X1,MU};R3={F,X1,MU,X2,NU};Rn={SS,F,X1,MU,X2};} else if(cs=="b2"){R2={F,X1,MU,NU};R3={F,X1,MU,NU,X2};Rn={SS,F,X1,MU};} else if(cs=="b3"){R2={F,X1,MU,NU,X3};R3={F,X1,MU,NU};Rn={SS,F,X1,MU};} else return 9;
  bool ev=argc>4&&string(argv[4])=="eval"; int maxd=argc>4&&!ev?atoi(argv[4]):24; long first=argc>5?atol(argv[5]):0,step=argc>6?atol(argv[6]):1;
  if(const char*s=getenv("SHIFT")){ istringstream z(s); double v; while(z>>v) shift.push_back((L)llround(v*ONE)); if((int)shift.size()!=nd) return 9; }
  ifstream in(argv[3]); string s; long n=0,bad=0,line=0;
  while(getline(in,s)){ long id=line++; if(id%step!=first) continue; istringstream z(s); double v; Box b; VL A(nd); bool rd=true;
    for(int i=0;i<4;i++){ if(!(z>>v)) rd=false; b.l[i]=(L)floor(ldexp(v,Q)); } for(int i=0;i<4;i++){ if(!(z>>v)) rd=false; b.h[i]=(L)ceil(ldexp(v,Q)); }      // ldexp is exact; outward
    norm=0; for(int i=0;i<nd;i++){ if(!(z>>v)) rd=false; A[i]=(L)llround(v*ONE); norm+=fabsl((long double)A[i]); } string rest; if(!rd||(z>>rest)){puts("bad line");return 9;}
    if(A[nd-1]<0){puts("negative multiplier of the inequality");return 9;}
    if(ev){ vector<T> f; forms(b,A,f); for(auto&t:f) printf("%.17g %.17g ",ldexp((double)t.c[0],-Q),ldexp((double)(s1(t)+s2(t)+t.r),-Q)); for(auto&t:f) printf("%.17g ",ldexp((double)low(t),-Q)); puts(""); continue; }
    n++; if(!check(b,A,0,maxd)){ bad++; printf("FAILED leaf %ld\n",id); } }
  if(!ev) printf("%s %s: leaves %ld, not verified %ld, boxes %ld, verified boxes %ld, skipped (n >= m) %ld, largest depth %d, smallest -L.rhs/|L|_1 %.3Le\n",argv[1],cs.c_str(),n,bad,nb,nv,no,deep,margin);
  return bad?2:0; }
