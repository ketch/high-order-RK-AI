// core35.h (from ../order16_31/core.h): right half of the 35-stage structure in level form; rows Pi, T_t, T_u.  Unknowns y = r2, r3, x6, x8, x10, w', w'' (variable z = s/c).
// eval gives T[2] (value of t_p at 1', times the weight), D[3], S[3] (without th), De[2]: the equations are T = 0, D = 0, S + K De De^T = 0.
#pragma once
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <string>
typedef std::complex<double> cd;
template<class B> struct RealOf{typedef B t;}; template<class X> struct RealOf<std::complex<X>>{typedef X t;};
template<class B,int N> struct Dual { B v; B d[N]; Dual(){} Dual(const typename RealOf<B>::t&x):v(x){for(int i=0;i<N;i++)d[i]=B(0);} Dual(const B&x,int k):v(x){for(int i=0;i<N;i++)d[i]=B(i==k?1:0);} };
#define DT template<class B,int N> inline Dual<B,N>
DT operator+(const Dual<B,N>&a,const Dual<B,N>&b){Dual<B,N> r;r.v=a.v+b.v;for(int i=0;i<N;i++)r.d[i]=a.d[i]+b.d[i];return r;}
DT operator-(const Dual<B,N>&a,const Dual<B,N>&b){Dual<B,N> r;r.v=a.v-b.v;for(int i=0;i<N;i++)r.d[i]=a.d[i]-b.d[i];return r;}
DT operator*(const Dual<B,N>&a,const Dual<B,N>&b){Dual<B,N> r;r.v=a.v*b.v;for(int i=0;i<N;i++)r.d[i]=a.d[i]*b.v+a.v*b.d[i];return r;}
DT operator/(const Dual<B,N>&a,const Dual<B,N>&b){Dual<B,N> r;B q=B(1)/b.v;r.v=a.v*q;for(int i=0;i<N;i++)r.d[i]=(a.d[i]-r.v*b.d[i])*q;return r;}
DT operator-(const Dual<B,N>&a){Dual<B,N> r;r.v=-a.v;for(int i=0;i<N;i++)r.d[i]=-a.d[i];return r;}
#define RB typename RealOf<B>::t
DT operator*(const RB&a,const Dual<B,N>&b){Dual<B,N> r;r.v=a*b.v;for(int i=0;i<N;i++)r.d[i]=a*b.d[i];return r;}
DT operator*(const Dual<B,N>&b,const RB&a){return a*b;}
DT operator+(const Dual<B,N>&a,const RB&b){Dual<B,N> r=a;r.v=a.v+b;return r;}
DT operator+(const RB&b,const Dual<B,N>&a){return a+b;}
DT operator-(const Dual<B,N>&a,const RB&b){Dual<B,N> r=a;r.v=a.v-b;return r;}
DT operator-(const RB&b,const Dual<B,N>&a){Dual<B,N> r;r.v=b-a.v;for(int i=0;i<N;i++)r.d[i]=-a.d[i];return r;}
DT operator/(const RB&b,const Dual<B,N>&a){Dual<B,N> r;r.v=b/a.v;B q=-r.v/a.v;for(int i=0;i<N;i++)r.d[i]=q*a.d[i];return r;}
template<class X> struct RealOf<Dual<X,7>>{typedef typename RealOf<X>::t t;};
template<class R> struct LinT { R c,D,P0[9],t[2][8],rel[4],Kd[3][4],al[4],sE[3],KE[3][5],fE[3],ho[3][8],m[6],nd[7]; };
typedef LinT<double> Lin;
template<class R> R str2(const char*s){ return (R)strtold(s,0); }
template<class R=double> std::vector<LinT<R>> readlin(const char*fn){ typedef LinT<R> Lin; FILE*f=fopen(fn,"r"); if(!f){perror(fn);exit(1);} int n; if(fscanf(f,"%d",&n)!=1)exit(1); std::vector<Lin> L(n); for(auto&l:L){int k; if(fscanf(f,"%d",&k)!=1||k!=(int)(sizeof(Lin)/sizeof(R))){fprintf(stderr,"bad constants %d\n",k);exit(1);} R*p=(R*)&l; char bu[200]; for(int i=0;i<k;i++){ if(fscanf(f,"%199s",bu)!=1)exit(1); p[i]=str2<R>(bu); }} fclose(f); return L; }
// rows (Pi0,T1,T2) at the stages 0..14 = 1',r2,r3,x6,x7,x8,x9,x10,x11,w',w'',p0,15',16',17'; P, Q: the two directions at the double stage z = 1; wg = ga*P[0]
template<class T> struct Raw { T h[15][3],P[3],Q[3],ga,nod[17],pz[16]; };
// S: sums of b t t {1, l, l^2}, b t u {1, l}, b u u, l = c - y4 = c_(17b)(1-z), modulo De De^T in S[0], S[3], S[5];  t1, t2: t at 1', 2'
template<class T> struct Out { T S[6],De[2],t1,t2,P0,Q0,pz1; T W[17],nod[17]; };
template<class T> struct Ev {
  typedef typename RealOf<T>::t X; typedef LinT<X> Lin; const Lin&G; T k6,k8,k10,K[3];
  struct R { T h[3]; };
  Ev(const Lin&g):G(g){}
  static T sq(const T&x){return x*x;}
  // (z - M) x = (a,b) for a level of two rows with parameter k
  void c2(const T&z,const T&k,const T&a,const T&b,T&x,T&y,bool adj=false)const{ T u=(G.D/X(12))*k, w=(X(1)/X(12))*k, p=z+w, r=z-X(1.)+u; x=p*a+u*b; y=w*a+r*b; if(!adj){T q=X(1.)/(p*r-u*w); x=x*q; y=y*q;} }
  void srcB(const T&e1,const T&e5,const T*a,T&x,T&y)const{ T r=(e5-e1-X(0.5)*(a[0]+a[1]))*k8; x=X(2.)*a[0]-G.D*r; y=X(2.)*a[1]+r; }
  void srcC(const T&e1,const T*a,const T*b,T&x,T&y)const{ T r=(a[0]+G.D*a[1]-X(0.5)*(b[0]+b[1]))*k10; x=X(3.)*b[0]-G.D*r; y=X(3.)*b[1]+(X(12)*(G.D+X(1)))*e1+r; }
  void srcD(const T&e1,const T*b,const T*c,T*g)const{ T r9=b[0]+G.D*b[1]; T r=-(G.rel[0]*e1+G.rel[1]*r9+G.rel[2]*c[0]+G.rel[3]*c[1]); for(int k=0;k<3;k++) g[k]=G.Kd[k][0]*e1+G.Kd[k][1]*r9+G.Kd[k][2]*c[0]+G.Kd[k][3]*c[1]+K[k]*r; }
  void lev2n(const T&z,const T*g,const T&n2,T*n)const{ n[2]=n2; n[1]=(z-K[2])*n2-g[2]; n[0]=z*n[1]-g[1]-K[1]*n2; }
  T q12(const T&z)const{ return ((z-K[2])*z-K[1])*z-K[0]; }
  T srcE(int j,const T&e1,const T&r11,const T*n)const{ return G.KE[j][0]*e1+G.KE[j][1]*r11+G.KE[j][2]*n[0]+G.KE[j][3]*n[1]+G.KE[j][4]*n[2]; }
  void fin(const T&z,const T&e1,const T&r11,const T*n,R&o)const{ T E[3]; for(int j=0;j<3;j++) E[j]=srcE(j,e1,r11,n)/(z-G.sE[j]); for(int p=0;p<3;p++) o.h[p]=G.ho[p][0]*e1+G.ho[p][1]*r11+G.ho[p][2]*n[0]+G.ho[p][3]*n[1]+G.ho[p][4]*n[2]+G.ho[p][5]*E[0]+G.ho[p][6]*E[1]+G.ho[p][7]*E[2]; }
  void fromC(const T&z,const T&e1,const T*b,const T*c,R&o)const{ T g[3],n[3]; srcD(e1,b,c,g); lev2n(z,g,(g[0]+z*(g[1]+z*g[2]))/q12(z),n); fin(z,e1,c[0]+G.D*c[1],n,o); }
  void fromB(const T&z,const T&e1,const T*a,const T*b,R&o)const{ T x,y,c[2]; srcC(e1,a,b,x,y); c2(z,k10,x,y,c[0],c[1]); fromC(z,e1,b,c,o); }
  void fromA(const T&z,const T&e1,const T&e5,const T*a,R&o)const{ T x,y,b[2]; srcB(e1,e5,a,x,y); c2(z,k8,x,y,b[0],b[1]); fromB(z,e1,a,b,o); }
  T P0(const T&z)const{ T t=X(1.)-G.c*z; T r=T(G.P0[8]); for(int i=7;i>=0;i--) r=r*t+G.P0[i]; return r; }
  T partner(const T&x)const{ return (X(1.)-x)/(X(1.)-(X(1)+G.D)*x); }
  void raw(const T*y,Raw<T>&o){
    const X D=G.D; T Z(X(0.)),O(X(1.)); T u=y[0],v=y[1],x6=y[2],x7=partner(x6),x8=y[3],x9=partner(x8),x10=y[4],x11=partner(x10),w1=y[5],w2=y[6]; k6=-X(12.)*x6*x7; k8=-X(12.)*x8*x9; k10=-X(12.)*x10*x11;
    T s=w1+w2,p=w1*w2; T p0=(G.al[3]-G.al[2]*s+G.al[1]*p)/(G.al[2]-G.al[1]*s+G.al[0]*p); K[0]=p*p0; K[1]=-(p+s*p0); K[2]=s+p0; T es=u+v,ep=u*v;
    R r[17]; int n=0; auto num=[&](const T&z){return k6*((X(1.)-es+X(2.)*ep)*z-ep)*(X(1)/X(12));}; 
    // 1'
    { T a[2]={T(-D),(X(1.)-X(2.)*es)/ep-D+X(12.)/k6}; fromA(Z,O,Z,a,r[0]); o.nod[0]=Z; n=1; }
    // u, v, x6, x7: residues of phi
    { T N[4]={u,v,x6,x7}; for(int i=0;i<4;i++){ T z=N[i]; T f=num(z)/(z*(z-X(1.))); for(int j=0;j<4;j++) if(j!=i) f=f/(z-N[j]); T a[2]={-D*f/(z-X(1.)),f/z}; fromA(z,Z,Z,a,r[n]); o.nod[n++]=z; } }
    auto YA=[&](const T&z,T*a){ T f=num(z)/(z*(z-X(1.))*(z-u)*(z-v)*(z-x6)*(z-x7)); T i1=X(1.)/(z-X(1.)),i0=X(1.)/z; a[0]=i1*i1-D*f*i1; a[1]=i0*i0+f*i0; };
    auto YB=[&](const T&z,const T*a,T*b){ T x,yy; srcB(X(1.)/z,X(1.)/(z-X(1.)),a,x,yy); c2(z,k8,x,yy,b[0],b[1]); };
    T a0[2]={Z,Z};
    { T N[2]={x8,x9}; for(int i=0;i<2;i++){ T z=N[i],a[2],x,yy,b[2]; YA(z,a); srcB(X(1.)/z,X(1.)/(z-X(1.)),a,x,yy); c2(z,k8,x,yy,b[0],b[1],true); T q=X(1.)/(z-N[1-i]); b[0]=b[0]*q; b[1]=b[1]*q; fromB(z,Z,a0,b,r[n]); o.nod[n++]=z; } }
    { T N[2]={x10,x11}; for(int i=0;i<2;i++){ T z=N[i],a[2],b[2],c[2],x,yy; YA(z,a); YB(z,a,b); srcC(X(1.)/z,a,b,x,yy); c2(z,k10,x,yy,c[0],c[1],true); T q=X(1.)/(z-N[1-i]); c[0]=c[0]*q; c[1]=c[1]*q; fromC(z,Z,a0,c,r[n]); o.nod[n++]=z; } }
    { T N[3]={w1,w2,p0}; for(int i=0;i<3;i++){ T z=N[i],a[2],b[2],c[2],x,yy,g[3],m[3]; YA(z,a); YB(z,a,b); srcC(X(1.)/z,a,b,x,yy); c2(z,k10,x,yy,c[0],c[1]); srcD(X(1.)/z,b,c,g); T n2=(g[0]+z*(g[1]+z*g[2]))/((z-N[(i+1)%3])*(z-N[(i+2)%3])); T g0[3]={Z,Z,Z}; lev2n(z,g0,n2,m); fin(z,Z,Z,m,r[n]); o.nod[n++]=z; } }
    for(int j=0;j<3;j++){ T z(G.sE[j]),a[2],b[2],c[2],x,yy,g[3],m[3]; YA(z,a); YB(z,a,b); srcC(X(1.)/z,a,b,x,yy); c2(z,k10,x,yy,c[0],c[1]); srcD(X(1.)/z,b,c,g); lev2n(z,g,(g[0]+z*(g[1]+z*g[2]))/q12(z),m); T e=G.fE[j]+srcE(j,X(1.)/z,c[0]+D*c[1],m); for(int q=0;q<3;q++) r[n].h[q]=G.ho[q][5+j]*e; o.nod[n++]=z; }
    // n = 15; double stage z = 1
    R P,Q; { T a[2]={O,Z}; fromA(O,Z,Z,a,P); T b[2]={Z,T(X(1.)/D)}; fromA(O,Z,O,b,Q); }
    // phi = 1/(D(z-1)) + ph1 : derivative of log((z-1) phi)
    T ph1=((X(1.)-es+X(2.)*ep)/(X(1.)-es+ep)-X(1.)-X(1.)/(X(1.)-u)-X(1.)/(X(1.)-v)-X(1.)/(X(1.)-x6)-X(1.)/(X(1.)-x7))*(X(1.)/D); T ga=-D*ph1;
    for(int i=0;i<15;i++){ for(int q=0;q<3;q++) o.h[i][q]=r[i].h[q]; o.pz[i]=P0(o.nod[i]); } for(int q=0;q<3;q++){o.P[q]=P.h[q];o.Q[q]=Q.h[q];} o.ga=ga; o.pz[15]=P0(O); o.nod[15]=o.nod[16]=O;
  }
  T Tp(int p,const T&z)const{ T t=X(1.)-G.c*z; T r=T(G.t[p][7]); for(int i=6;i>=0;i--) r=r*t+G.t[p][i]; return r; }
  // value at z = 0 of T_t(1) W - Pi(1) U_t = (b t)(1') Pi(1) as A + beta B
  void one(T&A,T&B){ R r,q; T Z(X(0.)),O(X(1.)); T a1[2]={T(-G.D),Z},a2[2]={Z,O}; fromA(Z,O,Z,a1,r); fromA(Z,Z,Z,a2,q); T t=Tp(0,Z),p=P0(Z); A=t*r.h[0]-p*r.h[1]; B=t*q.h[0]-p*q.h[1]; }
  // values g_0, g_t, g_u at a virtual stage z
  void gv(const T&z,R&r){ T Z(X(0.)); T a[2]={-G.D/(z-X(1.)),X(1.)/z}; fromA(z,Z,Z,a,r); }
  // t at the virtual stage, times g_0 and q(z): affine in K
  T Nt(const T&z){ R r; gv(z,r); return (Tp(0,z)*r.h[0]-P0(z)*r.h[1])*q12(z); }
  void run(const T*y,Out<T>&o){ Raw<T> R0; raw(y,R0); T O(X(1.)); for(int m=0;m<6;m++) o.S[m]=T(-G.m[m]);
    for(int i=0;i<15;i++){ o.nod[i]=R0.nod[i]; T w=R0.h[i][0]; o.W[i]=w/R0.pz[i]; T f=R0.pz[i]/w,l=G.c*(X(1.)-o.nod[i]); T a=f*R0.h[i][1]*R0.h[i][1],b=f*R0.h[i][1]*R0.h[i][2],c=f*R0.h[i][2]*R0.h[i][2]; o.S[0]=o.S[0]+a; o.S[1]=o.S[1]+l*a; o.S[2]=o.S[2]+l*l*a; o.S[3]=o.S[3]+b; o.S[4]=o.S[4]+l*b; o.S[5]=o.S[5]+c; }
    T t1=R0.P[1]/R0.P[0],t2=R0.P[2]/R0.P[0],pz=R0.pz[15],wg=R0.ga*R0.P[0]; T tt[2]={t1,t2}; o.W[15]=(wg+R0.Q[0])/pz; o.nod[15]=O; static const int id[3]={0,3,5};
    for(int m=0;m<3;m++){int a=m/2,b=(m+1)/2; o.S[id[m]]=o.S[id[m]]+pz*(tt[a]*R0.Q[1+b]+tt[b]*R0.Q[1+a]+tt[a]*tt[b]*(wg-R0.Q[0]));}
    o.De[0]=R0.Q[1]-t1*R0.Q[0]; o.De[1]=R0.Q[2]-t2*R0.Q[0]; o.P0=R0.P[0]; o.Q0=R0.Q[0]; o.pz1=pz;
    T b1=R0.h[0][0]/R0.pz[0]; o.t1=Tp(0,o.nod[0])-R0.h[0][1]/b1; T b2=R0.h[1][0]/R0.pz[1]; o.t2=Tp(0,o.nod[1])-R0.h[1][1]/b2; }
};
