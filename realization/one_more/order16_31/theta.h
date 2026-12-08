// theta.h: for fixed kappa (x8, x10, w', w'') the tree equations as explicit functions of k = 12/k6 and p = r2 r3 (NOTES.md, Section 3)
#pragma once
#include "lift.h"
typedef std::complex<double> Z;
struct Th { int n; Z th[6]; double mu[6]; Z V[6][3]; double be,cD[3],cS[3],De[2]; // D_m = cD_m - sum Re(mu c(1-th) V_m f), S_m = cS_m - sum Re(mu V_m f)
  double K[3],w2,p0; };
// all roots of a complex polynomial of degree n (Aberth)
static bool aberth(int n,const Z*a,Z*r,bool warm){ if(!warm) for(int i=0;i<n;i++) r[i]=Z(.5,0)+std::polar(1.+.1*i,.4+2*M_PI*i/n); for(int it=0;it<200;it++){ double mx=0; for(int i=0;i<n;i++){ Z p=a[n],d=0; for(int k=n-1;k>=0;k--){ d=d*r[i]+p; p=p*r[i]+a[k]; } if(p==0.) continue; Z q=p/d; Z s=0; for(int j=0;j<n;j++) if(j!=i) s+=1./(r[i]-r[j]); Z w=q/(1.-q*s); if(!std::isfinite(abs(w))){ r[i]+=Z(1e-3,2e-3); mx=1; continue; } r[i]-=w; mx=std::max(mx,abs(w)/(1e-3+abs(r[i]))); } if(mx<1e-13) return true; } return true; }
typedef Dual<Z,7> ZD;
struct KS { const Lin&G; Sys&S; KS(const Lin&g,Sys&s):G(g),S(s){}
  template<class T> void setk(Ev<T>&e,double x8,double x10,const double*K)const{ e.k8=T(-12*x8*par(x8)); e.k10=T(-12*x10*par(x10)); for(int i=0;i<3;i++) e.K[i]=T(K[i]); }
  double par(double x)const{ return (1-x)/(1-(1+G.D)*x); }
  // solutions w'' of Phi = 0 for given x8, x10, w': K (3), beta.  returns number
  int phi0(double x8,double x10,double w,double K[2][3],double*be,double*ww,double*pp)const{ const double*a=G.al; double den=a[1]-w*a[0]; double n1=(a[2]-w*a[1])/den,n0=(w*a[2]-a[3])/den; double f[2],ms[2]={-.731,1.387}; auto EF=[&](double m,double*KK,double*E,double*F){ double n=n0+n1*m; KK[0]=w*n; KK[1]=-(n+w*m); KK[2]=w+m; Ev<double> e(G); setk(e,x8,x10,KK); Ev<double>::R r,q; double a1[2]={-G.D,0},a2[2]={0,1}; e.fromA(0.,1.,0.,a1,r); e.fromA(0.,0.,0.,a2,q); double pz=e.P0(0.); for(int p=0;p<2;p++){ E[p]=S.tp[p]*r.h[0]/pz-r.h[1+p]; F[p]=S.tp[p]*q.h[0]/pz-q.h[1+p]; } };
    // Phi K0 is affine in m = w'' + p0 (Phi K0^2 is quadratic with the trivial zero K0 = 0)
    double KK[3],E[2],F[2]; for(int i=0;i<2;i++){ EF(ms[i],KK,E,F); f[i]=(E[0]*F[1]-E[1]*F[0])*KK[0]; } double m[1]={ms[0]-f[0]*(ms[1]-ms[0])/(f[1]-f[0])}; int n=0; for(int i=0;i<1;i++){ if(!std::isfinite(m[i])||fabs(m[i])>1e4) continue; EF(m[i],KK,E,F); double nn=n0+n1*m[i],dd=m[i]*m[i]-4*nn; if(dd<0) continue; dd=sqrt(dd); for(int j=0;j<3;j++) K[n][j]=KK[j]; be[n]=fabs(F[0])*1. > 0 ? -(E[0]*F[0]+E[1]*F[1])/(F[0]*F[0]+F[1]*F[1]) : NAN; ww[n]=(m[i]+dd)/2; pp[n]=(m[i]-dd)/2; n++; } return n; }
  double degcheck(double x8,double x10,double w)const{ return 0; }
  static Z f(const Lin&G,double be,double k,double p,Z t){ double la=be+G.D-k; Z d1=t*(t-1.),q=k*d1+(G.D+1)*t-1.; return (.5*t+p*((la/2+2)*t-1.))/(d1*q*(t*t-.5*t+p*(la/2*t+1.))); }
  static double ga(const Lin&G,double be,double k,double p){ double s=(1-p*(be+G.D-k))/2,k6=12/k,s6=1-k6*(G.D+1)/12,p6=-k6/12; return -((1-s+2*p)/(1-s+p)-1-(2-s)/(1-s+p)-(2-s6)/(1-s6+p6)); }
  // hidden nodes from k, p;  false if not real
  bool nodes(double be,double k,double p,double*u,double*v,double*x6)const{ double s=(1-p*(be+G.D-k))/2,d=s*s/4-p; if(d<0) return false; d=sqrt(d); *u=s/2+d; *v=s/2-d; double s6=1-(G.D+1)/k,p6=-1/k; d=s6*s6/4-p6; if(d<0) return false; *x6=s6/2+sqrt(d); return true; }
  bool setup(double x8,double x10,double w,double w2,double be,const double*K,Th&t,Z*warm,bool hw)const{
    Ev<Z>::R r; static thread_local LinT<double> const*dummy=0; (void)dummy; Ev<Z> e(G); setk(e,x8,x10,K); double x9=par(x8),x11=par(x10); auto den=[&](Z z){ return z*(z-1.)*(z-x8)*(z-x9)*(z-x10)*(z-x11)*e.q12(z)*(z-G.sE[0])*(z-G.sE[1])*(z-G.sE[2]); }; auto g=[&](Z z,Ev<Z>::R&r){ Z a[2]={-G.D/(z-1.),1./z}; e.fromA(z,Z(0),Z(0),a,r); };
    const int M=16; Z co[7]={}; double rad=1.3; for(int j=0;j<M;j++){ Z q=std::polar(1.,2*M_PI*(j+.5)/M),z=.5+rad*q; g(z,r); Z N=r.h[0]*den(z); Z c=1; for(int k=0;k<7;k++){ co[k]+=N*c/(double)M; c*=std::conj(q); } }
    Z ro[6]; if(hw) for(int i=0;i<6;i++) ro[i]=(warm[i]-.5)/rad; for(int k=0;k<7;k++) co[k]=co[k].real(); aberth(6,co,ro,hw); for(int i=0;i<6;i++) ro[i]=.5+rad*ro[i];
    // polish with the rational function
    Ev<ZD> ed(G); setk(ed,x8,x10,K); t.n=0; for(int i=0;i<6;i++){ Z z=ro[i]; if(z.imag()<-1e-9*(1+abs(z))) continue; bool re=fabs(z.imag())<=1e-9*(1+abs(z)); if(re) z=z.real(); Ev<ZD>::R rd; for(int it=0;it<4;it++){ ZD zd(z,0); ZD a[2]={-G.D/(zd-1.),1./zd}; ZD o(0.); ed.fromA(zd,o,o,a,rd); Z d=rd.h[0].v/rd.h[0].d[0]; if(it<3) z-=d; } if(!std::isfinite(abs(z))) return false; Z V=e.P0(z)/rd.h[0].d[0]; t.th[t.n]=z; t.mu[t.n]=re?1:2; t.V[t.n][0]=V*rd.h[1].v*rd.h[1].v; t.V[t.n][1]=V*rd.h[1].v*rd.h[2].v; t.V[t.n][2]=V*rd.h[2].v*rd.h[2].v; t.n++; if(t.n>5&&i<5) break; } if(hw||1) for(int i=0;i<6;i++) warm[i]=ro[i];
    int tot=0; for(int i=0;i<t.n;i++) tot+=(int)t.mu[i]; if(tot!=6) return false;
    // constants from a reference point without poles near the roots
    double best=1e300,bk=0,bp=0,bx=0,bu=0,bv=0; static const double X[6]={.83,.37,-.41,1.71,.61,2.9},Uu[5]={.29,-.37,1.43,.77,.12}; for(double x:X) for(double u:Uu){ double k=-1/(x*par(x)),la=be+G.D-k,v=(1-2*u)/(2+u*la),p=u*v; if(!std::isfinite(v)||fabs(v)>30) continue; double m=0; for(int i=0;i<t.n;i++){ Z ff=f(G,be,k,p,t.th[i]); for(int q=0;q<3;q++) m+=abs(ff*t.V[i][q])*(q==0?1:q==1?30:900); } double xx[4]={u,v,x,par(x)}; double nd[9]={0,1,x8,x9,x10,x11,w,w2,K[2]-w-w2}; for(double a:xx) for(double b:nd) m*=1+1e-2/fabs(a-b); if(m<best){best=m;bk=k;bp=p;bx=x;bu=u;bv=v;} }
    if(!(best<1e300)) return false; double y[7]={bu,bv,bx,x8,x10,w,w2}; Ev<double> er(G); Out<double> o; er.run(y,o); Raw<double> R; er.raw(y,R); for(int m=0;m<3;m++){ t.cD[m]=o.D[m]; t.cS[m]=o.S[m]; } for(int i=0;i<t.n;i++){ Z ff=t.mu[i]*f(G,be,bk,bp,t.th[i]); for(int m=0;m<3;m++){ t.cS[m]+=(ff*t.V[i][m]).real(); t.cD[m]+=(G.c*(1.-t.th[i])*ff*t.V[i][m]).real(); } } t.De[0]=o.De[0]; t.De[1]=o.De[1]; double n=hypot(t.De[0],t.De[1]); t.De[0]/=n; t.De[1]/=n; t.be=be; for(int i=0;i<3;i++) t.K[i]=K[i]; t.w2=w2; return std::isfinite(t.cD[0]+t.cS[0]); }
  void DS(const Th&t,double k,double p,double*D,double*Sm)const{ for(int m=0;m<3;m++){D[m]=t.cD[m];Sm[m]=t.cS[m];} for(int i=0;i<t.n;i++){ Z ff=t.mu[i]*f(G,t.be,k,p,t.th[i]),h=G.c*(1.-t.th[i])*ff; for(int m=0;m<3;m++){ Sm[m]-=(ff*t.V[i][m]).real(); D[m]-=(h*t.V[i][m]).real(); } } } };
