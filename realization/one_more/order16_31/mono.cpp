// mono.cpp CONST LIN SEED SECONDS OUT: all complex solutions of the seven tree equations with generic right-hand sides tau (D = tau_0..2, S replaced by S - tau_3..5) by monodromy,
// then the path tau -> 0.  Solutions are compared by the symmetric functions of the hidden nodes.
#include "core.h"
#include <chrono>
#include <unordered_map>
#ifdef LD
typedef long double RL;
#else
typedef double RL;
#endif
typedef std::complex<RL> C; typedef Dual<C,7> Du; struct Tau { C t[6]; };
struct Sol { C y[7]; };
static double now(){ using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
static double ab(const C&x){ return std::abs(std::complex<double>((double)x.real(),(double)x.imag())); }
struct Prob { const Lin&G; long nev=0; Prob(const Lin&g):G(g){}
  // F (7), J (7 x 7), Ft = dF/dtau . dir
  bool ev(const Sol&s,const Tau&t,const Tau&dir,C*F,C J[7][7],C*Ft){ nev++; Du y[7]; for(int i=0;i<7;i++) y[i]=Du(s.y[i],i); Ev<Du> e(G); Out<Du> o; e.run(y,o); Du f[7]; f[0]=o.T_[0]; f[1]=o.T_[1];
    for(int m=0;m<3;m++){ f[2+m]=o.D[m]; f[2+m].v-=t.t[m]; } double n=sqrt(ab(o.De[0].v)*ab(o.De[0].v)+ab(o.De[1].v)*ab(o.De[1].v)); if(!(n>0)||!std::isfinite(n)) return false; RL q=1/n; C qq(q); for(int k=0;k<2;k++){ o.De[k].v*=qq; for(int i=0;i<7;i++) o.De[k].d[i]*=qq; }
    Du S[3]; for(int m=0;m<3;m++){ S[m]=o.S[m]; S[m].v-=t.t[3+m]; } f[5]=o.De[1]*S[0]-o.De[0]*S[1]; f[6]=o.De[1]*S[1]-o.De[0]*S[2];
    for(int k=0;k<7;k++){ F[k]=f[k].v; for(int i=0;i<7;i++) J[k][i]=f[k].d[i]; if(!std::isfinite(ab(F[k]))) return false; }
    Ft[0]=Ft[1]=C(0); for(int m=0;m<3;m++) Ft[2+m]=-dir.t[m]; Ft[5]=-(o.De[1].v*dir.t[3]-o.De[0].v*dir.t[4]); Ft[6]=-(o.De[1].v*dir.t[4]-o.De[0].v*dir.t[5]); return true; } };
static bool solve7(C A[7][7],C*a,C*b){ // two right-hand sides, row scaling
  for(int i=0;i<7;i++){ double m=0; for(int j=0;j<7;j++) m=std::max(m,ab(A[i][j])); if(!(m>0)||!std::isfinite(m)) return false; RL q=1/m; for(int j=0;j<7;j++) A[i][j]*=q; a[i]*=q; b[i]*=q; }
  for(int k=0;k<7;k++){ int p=k; double m=0; for(int i=k;i<7;i++) if(ab(A[i][k])>m){m=ab(A[i][k]);p=i;} if(!(m>0)) return false; if(p!=k){ for(int j=k;j<7;j++) std::swap(A[k][j],A[p][j]); std::swap(a[k],a[p]); std::swap(b[k],b[p]); }
    C q=C(1)/A[k][k]; for(int i=k+1;i<7;i++){ C f=A[i][k]*q; for(int j=k+1;j<7;j++) A[i][j]-=f*A[k][j]; a[i]-=f*a[k]; b[i]-=f*b[k]; } }
  for(int k=6;k>=0;k--){ for(int j=k+1;j<7;j++){ a[k]-=A[k][j]*a[j]; b[k]-=A[k][j]*b[j]; } a[k]/=A[k][k]; b[k]/=A[k][k]; } return true; }
static double wt(const C&x){ return std::max(.05,std::min(ab(x),ab(x-C(1)))); }
static double nrm(const C*d,const Sol&s){ double m=0; for(int i=0;i<7;i++) m=std::max(m,ab(d[i])/wt(s.y[i])); return m; }
struct Track { Prob&P; long steps=0; Track(Prob&p):P(p){}
  static Tau at(const Tau&a,const Tau&d,double t){ Tau r; for(int i=0;i<6;i++) r.t[i]=a.t[i]+(RL)t*d.t[i]; return r; }
  bool newton(Sol&s,const Tau&t,double tol,int it,double*last=0,double big=.1){ Tau z{}; C F[7],J[7][7],Ft[7]; double prev=1e9; for(int k=0;k<it;k++){ if(!P.ev(s,t,z,F,J,Ft)||!solve7(J,F,Ft)) return false; double m=nrm(F,s); if(!(m<big)||(k>0&&m>.5*prev&&m>1e-7)) return false; for(int i=0;i<7;i++) s.y[i]-=F[i]; if(last)*last=m; if(m<tol) return true; prev=m; } return prev<1e-6; }
  bool slope(const Sol&s,const Tau&t,const Tau&d,C*k){ C F[7],J[7][7]; if(!P.ev(s,t,d,F,J,k)||!solve7(J,k,F)) return false; for(int i=0;i<7;i++) k[i]=-k[i]; return true; }
  // path from tau a to tau b;  returns the reached parameter (1 = success)
  double path(Sol&s,const Tau&a,const Tau&b,int maxst=3000,double hmin=1e-9){ Tau d; for(int i=0;i<6;i++) d.t[i]=b.t[i]-a.t[i]; double t=0,h=.02; int good=0;
    for(int st=0;st<maxst&&t<1;st++){ steps++; h=std::min(h,1-t); C k1[7],k2[7],k3[7],k4[7]; if(!slope(s,at(a,d,t),d,k1)) return t; double m=nrm(k1,s); if(h*m>.25) h=.25/m; if(h<hmin) return t; Sol q; bool ok=true; RL hh=h;
      for(int i=0;i<7;i++) q.y[i]=s.y[i]+hh/2*k1[i]; ok=slope(q,at(a,d,t+h/2),d,k2); if(ok){ for(int i=0;i<7;i++) q.y[i]=s.y[i]+hh/2*k2[i]; ok=slope(q,at(a,d,t+h/2),d,k3); } if(ok){ for(int i=0;i<7;i++) q.y[i]=s.y[i]+hh*k3[i]; ok=slope(q,at(a,d,t+h),d,k4); }
      if(ok){ C del[7]; double er=0; for(int i=0;i<7;i++){ q.y[i]=s.y[i]+hh/6*(k1[i]+(RL)2*k2[i]+(RL)2*k3[i]+k4[i]); del[i]=hh/6*(k1[i]-k2[i]-k3[i]+k4[i]); } er=nrm(del,s); ok=er<.02; double l=0; if(ok) ok=newton(q,at(a,d,t+h),1e-9,4,&l,2e-3); }
      if(ok){ s=q; t+=h; if(t>1-1e-14) t=1; if(++good>=3){ h*=2; good=0; } } else { h/=3; good=0; if(h<hmin) return t; } }
    return t; } };
static void inv(const Lin&G,const Sol&s,C*r){ Ev<C> e(G); const C*y=s.y; C x=e.partner(y[2]),w=y[5]+y[6],p=y[5]*y[6]; C p0=((RL)G.al[3]-(RL)G.al[2]*w+(RL)G.al[1]*p)/((RL)G.al[2]-(RL)G.al[1]*w+(RL)G.al[0]*p); r[0]=y[0]+y[1]; r[1]=y[0]*y[1]; r[2]=y[2]*x; r[3]=y[3]*e.partner(y[3]); r[4]=y[4]*e.partner(y[4]); r[5]=w+p0; r[6]=p*p0; }
struct Set { const Lin&G; std::vector<Sol> S; std::vector<std::array<C,7>> I; std::unordered_map<long long,std::vector<int>> H; Set(const Lin&g):G(g){}
  static C h(const C*r){ C q(0); static const double c[7]={.731,.419,.877,.563,.649,.337,.921}; for(int i=0;i<7;i++) q+=(RL)c[i]*r[i]/(RL)(1+ab(r[i])); return q; }
  int find(const Sol&s,bool add){ std::array<C,7> r; inv(G,s,r.data()); C q=h(r.data()); double x=(double)q.real()*1e4,y=(double)q.imag()*1e4; long long a=llround(floor(x)),b=llround(floor(y)); for(int i=-1;i<2;i++) for(int j=-1;j<2;j++){ auto it=H.find((a+i)*1000003LL+(b+j)); if(it!=H.end()) for(int k:it->second){ double m=0; for(int l=0;l<7;l++) m=std::max(m,ab(I[k][l]-r[l])/(.01+ab(r[l]))); if(m<1e-5) return k; } }
    if(add){ H[a*1000003LL+b].push_back(S.size()); S.push_back(s); I.push_back(r); return -1; } return -2; } };
static double SC[6]={1,1,1,1,1,1};
int main(int ac,char**av){ auto L=readlin(av[1]); int il=atoi(av[2])-1; const Lin&G=L[il]; int seed=atoi(av[3]); double T=atof(av[4]); FILE*fo=fopen(av[5],"wx"); if(!fo){perror(av[5]);return 1;} std::mt19937_64 rg(seed); std::normal_distribution<double> N; auto rc=[&](double s){return C((RL)(s*N(rg)),(RL)(s*N(rg)));}; Prob P(G); Track K(P); Set A(G); double t0=now();  auto rtau=[&](){ Tau t; for(int i=0;i<6;i++) t.t[i]=rc(SC[i]); return t; }; Tau base=rtau();
  // seeds: random nodes, T = 0 solved for w'' and r3, then tau from the point, then path to the base point
  int ns=0,tries=0; while(ns<(ac>6?atoi(av[6]):3)&&now()-t0<T){ tries++; Sol s; for(int i=0;i<7;i++) s.y[i]=C(.5)+rc(.5); bool ok=false; for(int it=0;it<60;it++){ Du y[7]; for(int i=0;i<7;i++) y[i]=Du(s.y[i],i); Ev<Du> e(G); Out<Du> o; e.run(y,o); C a=o.T_[0].d[1],b=o.T_[0].d[6],c=o.T_[1].d[1],d=o.T_[1].d[6],x=o.T_[0].v,z=o.T_[1].v,q=a*d-b*c; C u=(x*d-b*z)/q,v=(a*z-c*x)/q; double m=std::max(ab(u),ab(v)); if(!std::isfinite(m)||m>1e6) break; RL f=m>.3?.3/m:1; s.y[1]-=f*u; s.y[6]-=f*v; if(m<1e-11){ok=true;break;} }
    if(!ok) continue; Ev<C> e(G); Out<C> o; e.run(s.y,o); Tau t; for(int m=0;m<3;m++){ t.t[m]=o.D[m]; t.t[3+m]=o.S[m]; } double mx=0; for(int m=0;m<6;m++) mx=std::max(mx,ab(t.t[m])); double r=K.path(s,t,base,20000,1e-13); printf("seed try %d |tau| %.2g reached %.6f\n",tries,mx,r); fflush(stdout); if(r==1){ if(A.find(s,true)<0) ns++; } }
  long loops=0,fail=0,paths=0; std::vector<size_t> hist; double tm=now();
  while(now()-t0<T){ loops++; Tau a=rtau(),b=rtau(); size_t n0=A.S.size(); long back=0,f0=0; std::vector<Sol> cur(A.S); if(cur.size()>(size_t)4000){ std::shuffle(cur.begin(),cur.end(),rg); cur.resize(4000);} for(auto&s:cur){ if(now()-t0>T) break; Sol q=s; paths++; if(K.path(q,base,a)<1||K.path(q,a,b)<1||K.path(q,b,base)<1){ fail++; f0++; continue; } if(A.find(q,true)>=0) back++; }
    printf("loop %ld solutions %zu -> %zu tracked %zu known %ld failed %ld time %.0f steps/path %.0f ev %ld\n",loops,n0,A.S.size(),cur.size(),back,f0,now()-t0,(double)K.steps/paths,P.nev); fflush(stdout); if(A.S.size()==n0&&f0==0&&n0>3&&loops>12) break; if(A.S.size()==n0&&loops>40) break; }
  // targets tau = 0
  Tau z{}; long fin=0,re=0; std::vector<double> st; for(auto&s:A.S){ Sol q=s; double r=K.path(q,base,z,6000,1e-12); double l=1; bool ok=r==1&&K.newton(q,z,1e-12,6,&l); if(!ok){ st.push_back(r); continue; } fin++; C v[7]; inv(G,q,v); double im=0; for(int i=0;i<7;i++) im=std::max(im,fabs((double)v[i].imag())/(1e-3+ab(v[i]))); bool real=im<1e-6; re+=real; fprintf(fo,"%d %d %.2e",il+1,(int)real,im); for(int i=0;i<7;i++) fprintf(fo," %.17g %.17g",(double)q.y[i].real(),(double)q.y[i].imag()); fprintf(fo,"\n"); fflush(fo); if(real){ printf("REAL invariants:"); for(int i=0;i<7;i++) printf(" %.8g",(double)v[i].real()); printf(" y"); for(int i=0;i<7;i++) printf(" (%.5g,%.2g)",(double)q.y[i].real(),(double)q.y[i].imag()); puts(""); fflush(stdout);} }
  std::sort(st.begin(),st.end()); printf("END lin %d solutions generic %zu finite at tau=0 %ld real invariants %ld not finished %zu (median t %.6f) time %.0f\n",il+1,A.S.size(),fin,re,st.size(),st.size()?st[st.size()/2]:0.,now()-t0); }
