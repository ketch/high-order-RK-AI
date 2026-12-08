// theta35.h: for fixed outer unknowns x = (x8, x10, w', w''): K (level D), beta from t(1') = 0, zeros theta_k of g_0 and
// S_m = cS_m - sum_k V_mk phi(theta_k), phi(z) = fh(z) ((1-s+2p)z-p)/(z(z-1)), fh = 1/((k z(z-1)+(D+1)z-1)(z^2-sz+p)), s = r2+r3, p = r2 r3, k = beta+D-(1-2s)/p;
// the condition b C A t^2 = 0 is  X = g' sum_k V_0k theta_k fh(theta_k) + S_0 + Pi De_t^2/W5 = 0, g' = 6p-4s+3 (NOTES.md, Section 3)
#pragma once
#include "core35.h"
#include <chrono>
#include <array>
static double now(){ using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
typedef std::complex<double> Z; typedef Dual<Z,7> ZD;
static const int NT=8,NN=7+NT;
struct Tau { double t[7]; };
static bool lu(int n,double A[][NN],double*b){ for(int i=0;i<n;i++){ double m=0; for(int j=0;j<n;j++) m=std::max(m,fabs(A[i][j])); if(!(m>0)||!std::isfinite(m)) return false; m=1/m; for(int j=0;j<n;j++) A[i][j]*=m; b[i]*=m; }
  for(int k=0;k<n;k++){ int p=k; for(int i=k+1;i<n;i++) if(fabs(A[i][k])>fabs(A[p][k])) p=i; if(!(fabs(A[p][k])>1e-280)) return false; if(p!=k){ for(int j=k;j<n;j++) std::swap(A[k][j],A[p][j]); std::swap(b[k],b[p]); } double q=1/A[k][k]; for(int i=k+1;i<n;i++){ double f=A[i][k]*q; if(f==0) continue; for(int j=k+1;j<n;j++) A[i][j]-=f*A[k][j]; b[i]-=f*b[k]; } }
  for(int k=n-1;k>=0;k--){ for(int j=k+1;j<n;j++) b[k]-=A[k][j]*b[j]; b[k]/=A[k][k]; } return true; }
static void aberth(int n,const Z*a,Z*r,bool warm){ if(!warm) for(int i=0;i<n;i++) r[i]=std::polar(1.+.1*i,.4+2*M_PI*i/n); for(int it=0;it<200;it++){ double mx=0; for(int i=0;i<n;i++){ Z p=a[n],d=0; for(int k=n-1;k>=0;k--){ d=d*r[i]+p; p=p*r[i]+a[k]; } if(p==0.) continue; Z q=p/d,s=0; for(int j=0;j<n;j++) if(j!=i) s+=1./(r[i]-r[j]); Z w=q/(1.-q*s); if(!std::isfinite(abs(w))){ r[i]+=Z(1e-3,2e-3); mx=1; continue; } r[i]-=w; mx=std::max(mx,abs(w)/(1e-3+abs(r[i]))); } if(mx<1e-13) return; } }
struct Th { int n; Z th[NT]; double mu[NT]; Z V[NT][6]; double be,cS[6],De[2],K[3],p0,X0,P0,Q0,u0[2]; }; // X0 = Pi De_t^2, P0, Q0: rows of Pi at the double stage
struct In { double s,p,k,g; bool ok; In(double D,double be,double u,double v){ s=u+v; p=u*v; k=be+D-(1-2*s)/p; g=6*p-4*s+3; } };
struct KS { const Lin&G; int deg; long nset=0; KS(const Lin&g,int d):G(g),deg(d){}
  double par(double x)const{ return (1-x)/(1-(1+G.D)*x); }
  template<class T> void setk(Ev<T>&e,double x8,double x10,const double*K)const{ e.k8=T(-12*x8*par(x8)); e.k10=T(-12*x10*par(x10)); for(int i=0;i<3;i++) e.K[i]=T(K[i]); }
  bool getK(const double*x,double*K,double&p0)const{ double s=x[2]+x[3],p=x[2]*x[3]; const double*a=G.al; p0=(a[3]-a[2]*s+a[1]*p)/(a[2]-a[1]*s+a[0]*p); K[0]=p*p0; K[1]=-(p+s*p0); K[2]=s+p0; return std::isfinite(p0)&&fabs(p0)<1e4; }
  // fh(z): numerator p and denominator (multiplied by p)
  void nd(const In&q,double z,double&n,double&d)const{ n=q.p; d=(q.k*q.p*z*(z-1)+q.p*((G.D+1)*z-1))*(z*z-q.s*z+q.p); }
  Z fh(const In&q,Z z)const{ return 1./((q.k*z*(z-1.)+(G.D+1)*z-1.)*(z*z-q.s*z+q.p)); }
  static Z ph(const In&q,Z z){ return ((1-q.s+2*q.p)*z-q.p)/(z*(z-1.)); }
  double W5(const Th&t,const In&q)const{ double e=1-q.s+q.p,ga=-((1-q.s+2*q.p)/e-1-(2-q.s)/e-(q.k+G.D+1)/G.D); return (ga+q.g/e)*t.P0+t.Q0; }
  bool x6(const In&q,double&x)const{ double s=1-(G.D+1)/q.k,p=-1/q.k,d=s*s/4-p; if(!(d>=0)) return false; x=s/2+sqrt(d); return true; }
  template<class A> void coef(const A&F,int nc,double*co,double ctr,double rad)const{ const int M=32; Z c0[16]={}; for(int j=0;j<M;j++){ Z q=std::polar(1.,2*M_PI*(j+.5)/M),N=F(ctr+rad*q),c=1; for(int k=0;k<nc;k++){ c0[k]+=N*c/(double)M; c*=std::conj(q); } } for(int k=0;k<nc;k++) co[k]=c0[k].real(); }
  bool setup(const double*x,Th&t,Z*warm,bool hw){ nset++; double K[3]; if(!getK(x,K,t.p0)) return false; double x8=x[0],x10=x[1],x9=par(x8),x11=par(x10); for(int i=0;i<3;i++) t.K[i]=K[i]; { Ev<double> e(G); setk(e,x8,x10,K); double A,B; e.one(A,B); t.be=-A/B; if(!std::isfinite(t.be)) return false; }
    Ev<Z> e(G); setk(e,x8,x10,K); auto den=[&](Z z){ return z*(z-1.)*(z-x8)*(z-x9)*(z-x10)*(z-x11)*e.q12(z)*(z-G.sE[0])*(z-G.sE[1])*(z-G.sE[2]); }; double ctr=.5,rad=1.3; double co[16]; coef([&](Z z){ Ev<Z>::R r; e.gv(z,r); return r.h[0]*den(z); },deg+1,co,ctr,rad); Z cz[16],ro[NT]; for(int k=0;k<=deg;k++) cz[k]=co[k]; if(hw) for(int i=0;i<deg;i++) ro[i]=(warm[i]-ctr)/rad; aberth(deg,cz,ro,hw); for(int i=0;i<deg;i++) warm[i]=ro[i]=ctr+rad*ro[i];
    Ev<ZD> ed(G); setk(ed,x8,x10,K); t.n=0; int tot=0; for(int i=0;i<deg;i++){ Z z=ro[i]; if(z.imag()<-1e-9*(1+abs(z))) continue; bool re=fabs(z.imag())<=1e-9*(1+abs(z)); if(re) z=z.real(); Ev<ZD>::R rd; for(int it=0;it<4;it++){ ZD zd(z,0); ed.gv(zd,rd); if(it<3) z-=rd.h[0].v/rd.h[0].d[0]; } if(!std::isfinite(abs(z))) return false; Z V=e.P0(z)/rd.h[0].d[0],l=G.c*(1.-z),a=V*rd.h[1].v*rd.h[1].v,b=V*rd.h[1].v*rd.h[2].v; int q=t.n++; t.th[q]=z; t.mu[q]=re?1:2; tot+=re?1:2; t.V[q][0]=a; t.V[q][1]=l*a; t.V[q][2]=l*l*a; t.V[q][3]=b; t.V[q][4]=l*b; t.V[q][5]=V*rd.h[2].v*rd.h[2].v; if(t.n==deg) break; } if(tot!=deg) return false;
    double best=1e300,bu=0,bv=0,bx=0; static const double X[6]={.83,.37,-.41,1.71,.61,2.9},U[5]={.29,-.37,1.43,.77,.12}; for(double xx:X) for(double u:U){ double k=-1/(xx*par(xx)),la=t.be+G.D-k,v=(1-2*u)/(2+u*la); if(!std::isfinite(v)||fabs(v)>30) continue; In q0(G.D,t.be,u,v); double m=0; for(int i=0;i<t.n;i++){ Z ff=fh(q0,t.th[i])*ph(q0,t.th[i]); for(int q=0;q<6;q++) m+=abs(ff*t.V[i][q]); } double y[4]={u,v,xx,par(xx)},nn[9]={0,1,x8,x9,x10,x11,x[2],x[3],t.p0}; for(double a:y) for(double b:nn) m*=1+1e-2/fabs(a-b); if(m<best){best=m;bu=u;bv=v;bx=xx;} } if(!(best<1e300)) return false;
    double y[7]={bu,bv,bx,x8,x10,x[2],x[3]}; Ev<double> er(G); Out<double> o; er.run(y,o); In q0(G.D,t.be,bu,bv); for(int m=0;m<6;m++) t.cS[m]=o.S[m]; for(int i=0;i<t.n;i++){ Z ff=t.mu[i]*fh(q0,t.th[i])*ph(q0,t.th[i]); for(int m=0;m<6;m++) t.cS[m]+=(ff*t.V[i][m]).real(); } double n=hypot(o.De[0],o.De[1]); t.De[0]=o.De[0]/n; t.De[1]=o.De[1]/n; t.X0=o.pz1*o.De[0]*o.De[0]; t.P0=o.P0; t.Q0=o.Q0; return std::isfinite(t.cS[0]+t.cS[5]); }
  // S[0..5], S[6] = X, from the values fh(theta_k)
  void sums(const Th&t,double r2,double r3,double*S)const{ In q(G.D,t.be,r2,r3); for(int m=0;m<6;m++) S[m]=t.cS[m]; S[6]=0; for(int i=0;i<t.n;i++){ Z h=t.mu[i]*fh(q,t.th[i]),ff=h*ph(q,t.th[i]); for(int m=0;m<6;m++) S[m]-=(ff*t.V[i][m]).real(); S[6]+=q.g*(h*t.th[i]*t.V[i][0]).real(); } S[6]+=S[0]+t.X0/W5(t,q); } };
static void six(const Th&h,const double*S,double*F){ F[0]=S[1]; F[1]=S[2]; F[2]=S[4]; F[3]=h.De[1]*S[0]-h.De[0]*S[3]; F[4]=h.De[1]*S[3]-h.De[0]*S[5]; F[5]=S[6]; }
