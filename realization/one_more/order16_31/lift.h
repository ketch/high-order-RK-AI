#pragma once
// lift.h: lifted Newton method, used by lift.cpp and grid31.cpp.  lift.cpp CONST LIN SEED SECONDS OUT [PLANT] [M]: real zeros of the seven tree equations by a lifted Newton method (NOTES.md, Section 3):
// for the stages r2, r3, x6..x11, w', w'', p0 and for the double stage the reciprocal weights q_i are extra unknowns with the equations W_i q_i = 1, so that the equations have no poles at W_i = 0.
// LIN = 0: all linear solutions in turn.  PLANT = 1: planted problems (right-hand sides from a random point), each gets SECONDS.  M: number of reciprocal weights that are adapted at the start (default 5)
#include "core.h"
#include <chrono>
#include <set>
#include <array>
typedef double C; typedef Dual<C,7> Du; static const int NQ=12,NN=19;
static double now(){ using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
struct Tau { double t[6]; };
static bool lu(int n,double A[NN][NN],double*b){ for(int i=0;i<n;i++){ double m=0; for(int j=0;j<n;j++) m=std::max(m,fabs(A[i][j])); if(!(m>0)||!std::isfinite(m)) return false; m=1/m; for(int j=0;j<n;j++) A[i][j]*=m; b[i]*=m; }
  for(int k=0;k<n;k++){ int p=k; for(int i=k+1;i<n;i++) if(fabs(A[i][k])>fabs(A[p][k])) p=i; if(!(fabs(A[p][k])>1e-280)) return false; if(p!=k){ for(int j=k;j<n;j++) std::swap(A[k][j],A[p][j]); std::swap(b[k],b[p]); } double q=1/A[k][k]; for(int i=k+1;i<n;i++){ double f=A[i][k]*q; if(f==0) continue; for(int j=k+1;j<n;j++) A[i][j]-=f*A[k][j]; b[i]-=f*b[k]; } }
  for(int k=n-1;k>=0;k--){ for(int j=k+1;j<n;j++) b[k]-=A[k][j]*b[j]; b[k]/=A[k][k]; } return true; }
typedef Dual<C,7> D7;
struct St { double y[7],q[NQ]; };       // q[0..10]: stages 1..11 of Raw (reciprocal of W), q[11]: double stage (reciprocal of P0)
struct Sys { const Lin&G; double tp[2],te[3][2],scD[3],scS[3]; long nev=0; Sys(const Lin&g):G(g){ for(int p=0;p<2;p++){ tp[p]=0; for(int i=0;i<6;i++) tp[p]+=G.t[p][i]; } Ev<double> e(G); for(int j=0;j<3;j++){ double t=1-G.c*G.sE[j]; double pz=e.P0(G.sE[j]); (void)t; for(int p=0;p<2;p++) te[j][p]=G.ho[1+p][5+j]/G.ho[0][5+j]; (void)pz; } }
  // residuals F[19] and Jacobian; order: T (2), D (3), S (2), W q - 1 (12)
  bool ev(const St&s,const Tau&t,double*F,double J[NN][NN],Raw<Du>&r,bool raw=true){ nev++; if(raw){ Du y[7]; for(int i=0;i<7;i++) y[i]=Du(s.y[i],i); Ev<Du> e(G); e.raw(y,r); }
    for(int i=0;i<NN;i++) for(int j=0;j<NN;j++) J[i][j]=0; Du b1=r.h[0][0]/r.pz[0]; Du f0=tp[0]*b1-r.h[0][1],f1=tp[1]*b1-r.h[0][2]; F[0]=f0.v; F[1]=f1.v; for(int i=0;i<7;i++){J[0][i]=f0.d[i];J[1][i]=f1.d[i];}
    Du D[3],S[3]; double Dq[3][NQ]={},Sq[3][NQ]={}; for(int m=0;m<3;m++){ int a=m/2,b=(m+1)/2; Du x=(tp[a]*tp[b])*b1; D[m]=G.c*x-G.m[m]-t.t[m]; S[m]=x-(m==1?0.:1.)-t.t[3+m]; for(int j=0;j<3;j++){ Du z=(te[j][a]*te[j][b])*(r.h[12+j][0]*r.pz[12+j]); S[m]=S[m]+z; D[m]=D[m]+(G.c*(1-G.sE[j]))*z; } }
    for(int i=1;i<12;i++){ Du l=G.c*(1.-r.nod[i]); Du u1=r.pz[i]*r.h[i][1],e[3]={u1*r.h[i][1],u1*r.h[i][2],r.pz[i]*r.h[i][2]*r.h[i][2]}; double q=s.q[i-1]; for(int m=0;m<3;m++){ Du le=l*e[m]; S[m]=S[m]+q*e[m]; D[m]=D[m]+q*le; Sq[m][i-1]=e[m].v; Dq[m][i-1]=le.v; } }
    double q=s.q[11]; Du ta[2]={q*r.P[1],q*r.P[2]}; double tq[2]={r.P[1].v,r.P[2].v}; for(int m=0;m<3;m++){ int a=m/2,b=(m+1)/2; Du g=r.ga*r.P[1+b],x=ta[a]*r.Q[1+b]+ta[b]*r.Q[1+a]+ta[a]*(g-ta[b]*r.Q[0]); S[m]=S[m]+r.pz[15]*x; Sq[m][11]=r.pz[15].v*(tq[a]*r.Q[1+b].v+tq[b]*r.Q[1+a].v+tq[a]*(g.v-ta[b].v*r.Q[0].v)-ta[a].v*tq[b]*r.Q[0].v); }
    Du d1=r.Q[1]-ta[0]*r.Q[0],d2=r.Q[2]-ta[1]*r.Q[0]; double n=1/sqrt(d1.v*d1.v+d2.v*d2.v); if(!std::isfinite(n)) return false; d1=n*d1; d2=n*d2; double dq1=-n*tq[0]*r.Q[0].v,dq2=-n*tq[1]*r.Q[0].v;
    for(int m=0;m<3;m++){ F[2+m]=D[m].v; for(int i=0;i<7;i++) J[2+m][i]=D[m].d[i]; for(int i=0;i<NQ;i++) J[2+m][7+i]=Dq[m][i]; }
    for(int k=0;k<2;k++){ Du f=d2*S[k]-d1*S[k+1]; F[5+k]=f.v; for(int i=0;i<7;i++) J[5+k][i]=f.d[i]; for(int i=0;i<NQ;i++) J[5+k][7+i]=d2.v*Sq[k][i]-d1.v*Sq[k+1][i]; J[5+k][18]+=dq2*S[k].v-dq1*S[k+1].v; }
    for(int i=0;i<NQ;i++){ const Du&w=i<11?r.h[i+1][0]:r.P[0]; F[7+i]=w.v*s.q[i]-1; for(int j=0;j<7;j++) J[7+i][j]=w.d[j]*s.q[i]; J[7+i][7+i]=w.v; }
    for(int i=0;i<NN;i++) if(!std::isfinite(F[i])) return false; return true; } };
static double wt(double x){ return std::max(.03,std::min(fabs(x),fabs(x-1))); }
static void invar(const Lin&G,const double*y,double*r){ Ev<double> e(G); double w=y[5]+y[6],p=y[5]*y[6],p0=(G.al[3]-G.al[2]*w+G.al[1]*p)/(G.al[2]-G.al[1]*w+G.al[0]*p); r[0]=y[0]+y[1]; r[1]=y[0]*y[1]; r[2]=y[2]*e.partner(y[2]); r[3]=y[3]*e.partner(y[3]); r[4]=y[4]*e.partner(y[4]); r[5]=w+p0; r[6]=p*p0; }
struct Solver { Sys&S; std::mt19937_64&rg; Solver(Sys&s,std::mt19937_64&r):S(s),rg(r){} double U(double a,double b){ return a+(b-a)*std::uniform_real_distribution<double>()(rg); }
  double node(){ return U(0,1)<.7?U(-.3,1.5):.5+.5*tan(U(-1.45,1.45)); }
  bool start(double*y){ for(int tr=0;tr<200;tr++){ for(int i=0;i<7;i++) y[i]=node(); for(int it=0;it<40;it++){ Du d[7]; for(int i=0;i<7;i++) d[i]=Du(y[i],i); Ev<Du> e(S.G); Raw<Du> r; e.raw(d,r); Du b1=r.h[0][0]/r.pz[0]; Du f0=S.tp[0]*b1-r.h[0][1],f1=S.tp[1]*b1-r.h[0][2]; double q=f0.d[1]*f1.d[6]-f0.d[6]*f1.d[1],u=(f0.v*f1.d[6]-f0.d[6]*f1.v)/q,v=(f0.d[1]*f1.v-f1.d[1]*f0.v)/q,m=std::max(fabs(u)/wt(y[1]),fabs(v)/wt(y[6])); if(!std::isfinite(m)||m>1e4) break; double f=m>.5?.5/m:1; y[1]-=f*u; y[6]-=f*v; if(m<1e-10) return fabs(y[1])<50&&fabs(y[6])<50; } } return false; }
  // lifted Newton; returns true if converged
  bool run(St&s,const Tau&t,int M,int maxit,int&it){ double F[NN],J[NN][NN]; Raw<Du> r; for(int i=0;i<NQ;i++) s.q[i]=0; if(!S.ev(s,t,F,J,r)) return false; for(int i=0;i<NQ;i++) s.q[i]=1/(i<11?r.h[i+1][0].v:r.P[0].v);
    if(M==5){ if(!S.ev(s,t,F,J,r,false)) return false; int id[11]; for(int i=0;i<11;i++) id[i]=i; std::shuffle(id,id+11,rg); double A[NN][NN],b[NN]; for(int i=0;i<5;i++){ b[i]=-F[2+i]; for(int k=0;k<5;k++) A[i][k]=J[2+i][7+id[k]]; } if(!lu(5,A,b)) return false; for(int k=0;k<5;k++) s.q[id[k]]+=b[k]; }
    for(it=0;it<maxit;it++){ if(!S.ev(s,t,F,J,r,true)) return false; double cs[NQ]; for(int i=0;i<NQ;i++){ double w=i<11?r.h[i+1][0].v:r.P[0].v; cs[i]=std::max(fabs(s.q[i]),0.); (void)w; if(!(cs[i]>0)) cs[i]=1; for(int k=0;k<NN;k++) J[k][7+i]*=cs[i]; } for(int i=0;i<NN;i++) F[i]=-F[i]; if(!lu(NN,J,F)) return false; double m=0; for(int i=0;i<7;i++) m=std::max(m,fabs(F[i])/wt(s.y[i])); if(!std::isfinite(m)) return false; double mq=0; for(int i=0;i<NQ;i++) mq=std::max(mq,fabs(F[7+i])); double f=m>.5?.5/m:1; for(int i=0;i<7;i++){ s.y[i]+=f*F[i]; if(fabs(s.y[i])>200) return false; } for(int i=0;i<NQ;i++) s.q[i]+=f*F[7+i]*cs[i]; if(m<1e-7&&mq<1e-4) return true; } return false; } };
