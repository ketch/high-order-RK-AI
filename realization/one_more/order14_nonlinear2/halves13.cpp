// Exhaustive enumeration of the first stages of one end over F_q (see NOTES.md, Sections 2 and 3).
// usage: halves q Q mend d4 outfile [mergefrom [labels]]     Q = top order (5, 6, 7), mend = number of stages of the half, d4 = dim F_4 (3 or 4)
// A state: the rows r_i (one per stage, highest possible order) with moments on t^1..t^o, entries at the stages (grouped by node),
// value "one" = r eta (affine in free parameters w), and r_iA, r_i(C-x_i) as combinations of earlier rows.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <unordered_map>
#include <map>
#include <algorithm>
using namespace std;
typedef unsigned short u16; typedef long long ll;
static int labels=0; static int q, Q, mend, d4, mergefrom=99; static int inv_[2048];
static inline int md(ll a){ a%=q; return a<0?a+q:a; }
const int MR=10, MC=14, MW=4;           // rows kept, stage coordinates, free parameters
struct Row{ u16 o, x, st; u16 mom[8]; u16 eps[MC]; u16 one[1+MW]; u16 A[MR], C[MR]; };
struct State{ u16 m, n, nc, nw; u16 n4, n5, n6, fone, rel; u16 cn[MC]; Row r[MR]; u16 path[16]; u16 lab; u16 fn[16][8]; };  // path: node + order code of each stage
typedef vector<vector<int>> Mat;
static int rref(Mat&M,int ncol,vector<int>&piv){ int r=0; piv.clear(); for(int c=0;c<ncol&&r<(int)M.size();c++){ int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0)continue; swap(M[p],M[r]); int iv=inv_[M[r][c]]; for(auto&v:M[r]) v=(ll)v*iv%q; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ int f=q-M[i][c]; for(size_t k=0;k<M[i].size();k++) M[i][k]=(M[i][k]+(ll)f*M[r][k])%q; } piv.push_back(c); r++; } M.resize(r); return r; }
static Mat nullsp(Mat E,int nv){ vector<int> piv; rref(E,nv,piv); Mat N; vector<char> is(nv,0); for(int c:piv) is[c]=1; for(int f=0;f<nv;f++) if(!is[f]){ vector<int> v(nv,0); v[f]=1; for(size_t i=0;i<piv.size();i++) v[piv[i]]=md(-E[i][f]); N.push_back(v);} return N; }
static void app(string&k,int v){ k.push_back((char)(v&255)); k.push_back((char)(v>>8)); }
// smallest order still available for later stages
static int kmin(const State&s){ if(Q>=5 && s.n4>0) return 4; if(Q>=6 && s.n5>0) return 5; if(Q>=7 && s.n6>0) return 6; return Q; }
static bool faithful(const State&s,int j){ Mat M; for(int i=0;i<s.n;i++) if(s.r[i].o>=j){ vector<int> v(j); for(int t=0;t<j;t++) v[t]=s.r[i].mom[t+1]; M.push_back(v);} size_t d=M.size(); vector<int> p; return rref(M,j,p)==(int)d; }
static string key(const State&s,bool final_,bool flagonly=false){ string k; app(k,s.lab); app(k,s.n5*4+s.n6+16*s.n4); int k0=final_?Q:kmin(s); int lo=k0-1; vector<int> piv;
  for(int j=lo;j<=Q;j++){ Mat M; for(int i=0;i<s.n;i++) if(s.r[i].o>=j){ vector<int> v(j); for(int t=0;t<j;t++) v[t]=s.r[i].mom[t+1]; M.push_back(v);} app(k,(int)M.size()); rref(M,j,piv); app(k,(int)M.size()); for(auto&v:M) for(int a:v) app(k,a); }
  if(final_||flagonly) return k;
  // extended matrix on R_lo: moments | eps | one
  Mat M; int W=lo+s.nc+1+s.nw; for(int i=0;i<s.n;i++) if(s.r[i].o>=lo){ vector<int> v(W); for(int t=0;t<lo;t++) v[t]=s.r[i].mom[t+1]; for(int a=0;a<s.nc;a++) v[lo+a]=s.r[i].eps[a]; for(int a=0;a<=s.nw;a++) v[lo+s.nc+a]=s.r[i].one[a]; M.push_back(v);} int d=M.size(); int rk=rref(M,W,piv); (void)rk; bool fa=true; for(int c:piv) if(c>=lo) fa=false; app(k,d); app(k,s.fone+2*s.rel); if(fa) d=M.size();
  if(!fa||(int)M.size()<d){ app(k,60000); for(int j=lo+1;j<=Q;j++){ Mat M2; for(int i=0;i<s.n;i++) if(s.r[i].o>=j){ vector<int> v(s.nc+j); for(int t=0;t<j;t++) v[t]=s.r[i].mom[t+1]; for(int a=0;a<s.nc;a++) v[j+a]=s.r[i].eps[a]; M2.push_back(v);} rref(M2,j+s.nc,piv); for(auto&v:M2) for(int a:v) app(k,a);} for(int a=0;a<s.nc;a++) app(k,s.cn[a]); for(auto&v:M) for(int a:v) app(k,a); return k; }
  map<int,Mat> g; for(int a=0;a<s.nc;a++){ vector<int> v(d); bool nz=false; for(int i=0;i<d;i++){ v[i]=M[i][lo+a]; nz|=v[i]!=0;} if(nz) g[s.cn[a]].push_back(v);} 
  for(auto&e:g){ app(k,50000+e.first); rref(e.second,d,piv); app(k,(int)e.second.size()); for(auto&v:e.second) for(int a:v) app(k,a);} 
  Mat w; for(int b=1;b<=s.nw;b++){ vector<int> v(d); for(int i=0;i<d;i++) v[i]=M[i][lo+s.nc+b]; w.push_back(v);} rref(w,d,piv); vector<int> c(d); for(int i=0;i<d;i++) c[i]=M[i][lo+s.nc]; for(size_t i=0;i<piv.size();i++){ int f=c[piv[i]]; for(int t=0;t<d;t++) c[t]=md(c[t]-(ll)f*w[i][t]); } app(k,40000); app(k,(int)w.size()); for(auto&v:w) for(int a:v) app(k,a); for(int a:c) app(k,a);
  return k; }
static long long nunf=0, nK=0; static int KQ[8];      // KQ: the polynomial of V_Q annihilated by V_{Q-1} for B, coefficients of t^1..t^Q
static void makeK(){ vector<ll> f(2*Q+2,1); for(int i=1;i<2*Q+2;i++) f[i]=f[i-1]*(i%q)%q; Mat E; for(int i=1;i<Q;i++){ vector<int> e(Q); for(int j=1;j<=Q;j++) e[j-1]=f[i]*f[j]%q*inv_[f[i+j+1]]%q; E.push_back(e);} Mat N=nullsp(E,Q); if(N.size()!=1||!N[0][0]){fprintf(stderr,"prime not admissible\n");exit(1);} ll iv=inv_[N[0][0]]; for(int j=1;j<=Q;j++) KQ[j]=N[0][j-1]*iv%q; }
// scales c (t_actual = c t) for which all rows of order Q kill K(ct)
static vector<int> scales(const State&s){ vector<int> S; for(int c=1;c<q;c++){ bool ok=true; for(int i=0;i<s.n&&ok;i++) if(s.r[i].o>=Q){ ll a=0,p=1; for(int j=1;j<=Q;j++){ p=p*c%q; a+=p*KQ[j]%q*s.r[i].mom[j]; } ok=a%q==0; } if(ok) S.push_back(c);} return S; }
// drop rows that are no longer needed (order < lo), then unused coordinates
static void prune(State&s,int lo){ int mp[MR]; int n=0; State t=s; for(int i=0;i<s.n;i++) mp[i]=s.r[i].o>=lo?n++:-1; for(int i=0;i<s.n;i++) if(mp[i]>=0){ Row&R=t.r[mp[i]]; R=s.r[i]; memset(R.A,0,sizeof R.A); memset(R.C,0,sizeof R.C); for(int j=0;j<s.n;j++) if(mp[j]>=0){ R.A[mp[j]]=s.r[i].A[j]; R.C[mp[j]]=s.r[i].C[j]; } } t.n=n; for(int i=n;i<MR;i++) memset(&t.r[i],0,sizeof(Row));
  int nc=0; for(int a=0;a<s.nc;a++){ bool nz=false; for(int i=0;i<n;i++) nz|=t.r[i].eps[a]!=0; if(!nz) continue; t.cn[nc]=t.cn[a]; for(int i=0;i<n;i++) t.r[i].eps[nc]=t.r[i].eps[a]; nc++; } for(int a=nc;a<MC;a++){ t.cn[a]=0; for(int i=0;i<n;i++) t.r[i].eps[a]=0; } t.nc=nc; 
  int nw=0; for(int b=1;b<=s.nw;b++){ bool nz=false; for(int i=0;i<n;i++) nz|=t.r[i].one[b]!=0; if(!nz) continue; nw++; for(int i=0;i<n;i++) t.r[i].one[nw]=t.r[i].one[b]; } for(int b=nw+1;b<=MW;b++) for(int i=0;i<n;i++) t.r[i].one[b]=0; t.nw=nw; s=t;
  // relaxation if R_lo is not faithful on V_lo: keep only combinations of entries (per node) that vanish on the kernel Z; "one" only if it vanishes on Z
  vector<int> I; for(int i=0;i<s.n;i++) if(s.r[i].o>=lo) I.push_back(i); int d=I.size(); Mat E; for(int j=1;j<=lo;j++){ vector<int> e(d); for(int a=0;a<d;a++) e[a]=s.r[I[a]].mom[j]; E.push_back(e);} Mat Z=nullsp(E,d); if(Z.empty()) return; s.rel=1;
  for(auto&z:Z) for(int b=0;b<=s.nw;b++){ ll a=0; for(int i=0;i<d;i++) a+=(ll)z[i]*s.r[I[i]].one[b]; if(a%q) s.fone=1; } if(s.fone){ s.nw=0; for(int i=0;i<s.n;i++) memset(s.r[i].one,0,sizeof s.r[i].one); }
  map<int,vector<int>> g; for(int a=0;a<s.nc;a++) g[s.cn[a]].push_back(a); State u=s; int mc=0; for(int i=0;i<s.n;i++) memset(u.r[i].eps,0,sizeof u.r[i].eps); for(auto&e:g){ int mu=e.second.size(); Mat H; for(auto&z:Z){ vector<int> h(mu); for(int b=0;b<mu;b++){ ll a=0; for(int i=0;i<d;i++) a+=(ll)z[i]*s.r[I[i]].eps[e.second[b]]; h[b]=a%q;} H.push_back(h);} Mat N=nullsp(H,mu); for(auto&c:N){ u.cn[mc]=e.first; bool nz=false; for(int i=0;i<s.n;i++){ ll a=0; for(int b=0;b<mu;b++) a+=(ll)c[b]*s.r[i].eps[e.second[b]]; u.r[i].eps[mc]=a%q; nz|=u.r[i].eps[mc]!=0; } if(nz) mc++; else for(int i=0;i<s.n;i++) u.r[i].eps[mc]=0; } } u.nc=mc; for(int a=mc;a<MC;a++) u.cn[a]=0; s=u; }
// ---- merging of states with the same flag (option): E_y := intersection of the spaces E_y, "one" := affine hull. The result allows a superset.
static Mat inter(const Mat&X,const Mat&Y,int d){ Mat A=nullsp(X,d),B=nullsp(Y,d); for(auto&b:B) A.push_back(b); return nullsp(A,d); }
struct Prof{ map<int,Mat> E; Mat w; vector<int> c; bool fone; };
static Prof prof(const State&s,int lo,vector<int>&piv,int&d){ Mat M; int W=lo+s.nc+1+s.nw; for(int i=0;i<s.n;i++) if(s.r[i].o>=lo){ vector<int> v(W); for(int t=0;t<lo;t++) v[t]=s.r[i].mom[t+1]; for(int a=0;a<s.nc;a++) v[lo+a]=s.r[i].eps[a]; for(int a=0;a<=s.nw;a++) v[lo+s.nc+a]=s.r[i].one[a]; M.push_back(v);} d=rref(M,W,piv); for(int c:piv) if(c>=lo){fprintf(stderr,"profile not defined on the quotient\n");exit(1);} Prof P; P.fone=s.fone; for(int a=0;a<s.nc;a++){ vector<int> v(d); for(int i=0;i<d;i++) v[i]=M[i][lo+a]; P.E[s.cn[a]].push_back(v);} vector<int> p; for(auto&e:P.E) rref(e.second,d,p); for(int b=0;b<=s.nw;b++){ vector<int> v(d); for(int i=0;i<d;i++) v[i]=M[i][lo+s.nc+b]; if(b) P.w.push_back(v); else P.c=v; } rref(P.w,d,p); return P; }
static bool mergeinto(State&s,const State&t,int lo){ // returns true if s changed
  vector<int> ps,pt; int d,dt; Prof S=prof(s,lo,ps,d),T=prof(t,lo,pt,dt); if(d!=dt||ps!=pt){fprintf(stderr,"merge\n");exit(1);} bool ch=false; map<int,Mat> E; for(auto&e:S.E) if(!e.second.empty()){ auto f=T.E.find(e.first); if(f==T.E.end()){ch=true;continue;} Mat I=inter(e.second,f->second,d); if(I.size()<e.second.size()) ch=true; if(!I.empty()) E[e.first]=I; }
  bool fone=S.fone||T.fone; if(fone!=S.fone) ch=true; Mat w=S.w; vector<int> p; if(!fone){ size_t w0=w.size(); for(auto&v:T.w) w.push_back(v); vector<int> df(d); for(int i=0;i<d;i++) df[i]=md(T.c[i]-S.c[i]); w.push_back(df); rref(w,d,p); if(w.size()>w0) ch=true; if((int)w.size()>MW||(int)w.size()==d) { if(!fone) ch=true; fone=true; } }
  if(t.rel&&!s.rel){ s.rel=1; } if(!ch) return false; s.fone=fone; int nc=0; for(int i=0;i<s.n;i++){ memset(s.r[i].eps,0,sizeof s.r[i].eps);} memset(s.cn,0,sizeof s.cn); auto ev=[&](const Row&R,const vector<int>&f){ ll a=0; for(int j=0;j<d;j++) a+=(ll)R.mom[ps[j]+1]*f[j]; return (int)(a%q); }; for(auto&e:E) for(auto&f:e.second){ s.cn[nc]=e.first; for(int i=0;i<s.n;i++) s.r[i].eps[nc]=ev(s.r[i],f); nc++; } s.nc=nc; for(int i=0;i<s.n;i++) memset(s.r[i].one,0,sizeof s.r[i].one); s.nw=0; if(!fone){ s.nw=w.size(); for(int i=0;i<s.n;i++){ s.r[i].one[0]=ev(s.r[i],S.c); for(size_t b=0;b<w.size();b++) s.r[i].one[b+1]=ev(s.r[i],w[b]); } } return true; }
// solutions (alpha, sigma, nu1) of order k at node x; I = rows of order >= k-1
static Mat solve(const State&s,int k,int x,const vector<int>&I,bool useone){ int d=I.size(), nv=2*d+1; Mat E; for(int j=1;j<k;j++){ vector<int> e(nv,0); for(int a=0;a<d;a++){ const Row&R=s.r[I[a]]; ll v=(ll)(j+1)*R.mom[j]; if(j>1) v-=(ll)x*j%q*R.mom[j-1]; e[a]=md(v); e[d+a]=md(-(int)R.mom[j]); } if(j==1) e[2*d]=md(-x); E.push_back(e);} 
  for(int c=0;c<s.nc;c++) if(s.cn[c]==x){ vector<int> e(nv,0); bool nz=false; for(int a=0;a<d;a++){ e[d+a]=s.r[I[a]].eps[c]; nz|=e[d+a]!=0;} if(nz) E.push_back(e);} 
  if(x==0&&useone&&!s.fone){ vector<int> e(nv,0); for(int a=0;a<d;a++) e[d+a]=md(-(int)s.r[I[a]].one[0]); e[2*d]=1; E.push_back(e);} 
  return nullsp(E,nv); }
// labels (d4 = 3, Q = 7): bit 0: type II (c_7 = c_6); bits 1-2 at stage 9: 1 alpha, 2 beta, 3 gamma
static void label(State&s){ for(int j=1;j<8;j++) s.fn[s.m][j]=s.r[s.n-1].mom[j]; if(!labels||d4!=3) return; if(s.m==7) s.lab=(s.path[6]%2048==s.path[7]%2048); if(s.m==9&&Q==7){ Mat M; for(int i=5;i<=7;i++){ vector<int> v(4); for(int j=0;j<4;j++) v[j]=s.fn[i][j+1]; M.push_back(v);} Mat L=nullsp(M,4); int t; if(L.size()!=1) t=4; else { ll a=0; for(int j=0;j<4;j++) a+=(ll)L[0][j]*s.fn[8][j+1]; if(a%q==0) t=3; else { Mat P(2,vector<int>(5)); for(int j=1;j<=5;j++){ P[0][j-1]=s.fn[7][j]; P[1][j-1]=(ll)s.fn[9][j+1]*inv_[j+1]%q; } vector<int> p; t=rref(P,5,p)<=1?1:2; } } s.lab+=2*t; } }
template<class F> static void extend1(const State&s,int k,int x,F emit){ vector<int> I,T; for(int i=0;i<s.n;i++){ if(s.r[i].o>=k-1) I.push_back(i); if(s.r[i].o>=k) T.push_back(i);} int d=I.size(), nv=2*d+1; vector<int> pos(s.n,-1); for(int a=0;a<d;a++) pos[I[a]]=a;
  Mat N=solve(s,k,x,I,true);
  if(x==1&&k<Q&&s.rel&&!faithful(s,k-1)){ // a row with functional 0 may exist: "null stage" (node not recorded, code 2046)
    State n=s; Row&R=n.r[s.n]; memset(&R,0,sizeof R); R.o=k; R.st=s.m+1; n.n++; n.m++; if(k==5) n.n5--; if(k==6) n.n6--; n.path[n.m]=2046+2048*k; emit(n); }
  if(N.size()<=T.size()) return;   // trivial solutions are independent
  Mat Tr; for(int i:T){ vector<int> v(nv,0); for(int j=0;j<s.n;j++){ if(s.r[i].A[j]){ if(pos[j]<0){fprintf(stderr,"bad A\n");exit(1);} v[pos[j]]=s.r[i].A[j]; } if(s.r[i].C[j]){ if(pos[j]<0){fprintf(stderr,"bad C\n");exit(1);} v[d+pos[j]]=s.r[i].C[j]; } } v[d+pos[i]]=md((int)v[d+pos[i]]+(int)s.r[i].x-x); v[2*d]=s.r[i].mom[1]; Tr.push_back(v);} 
  // kernel Z of R_{k-1} on V_{k-1}: shifts of alpha
  Mat Zt; { Mat E; for(int j=1;j<k;j++){ vector<int> e(d); for(int a=0;a<d;a++) e[a]=s.r[I[a]].mom[j]; E.push_back(e);} Mat Z=nullsp(E,d); for(auto&z:Z){ vector<int> v(nv,0); for(int a=0;a<d;a++) v[a]=z[a]; Zt.push_back(v); if(s.rel){ vector<int> w(nv,0); for(int a=0;a<d;a++) w[d+a]=z[a]; Zt.push_back(w);} else {fprintf(stderr,"Z without relaxation\n");exit(1);} } }
  bool unf=!Zt.empty(); if(unf) nunf++;
  Mat B=Tr; for(auto&z:Zt) B.push_back(z); vector<int> piv; rref(B,nv,piv); 
  Mat Cp; for(auto v:N){ for(size_t i=0;i<piv.size();i++) if(v[piv[i]]){ int f=v[piv[i]]; for(int t=0;t<nv;t++) v[t]=md(v[t]-(ll)f*B[i][t]); } Cp.push_back(v);} vector<int> pc; int g=rref(Cp,nv,pc); if(g==0) return;
  // classes that have order k+1
  Mat Hi; if(k<Q&&!unf){ vector<int> J; for(int i=0;i<s.n;i++) if(s.r[i].o>=k) J.push_back(i); if(1){ Mat H=solve(s,k+1,x,J,true); int dj=J.size(); for(auto&h:H){ vector<int> v(nv,0); for(int a=0;a<dj;a++){ v[pos[J[a]]]=h[a]; v[d+pos[J[a]]]=h[dj+a]; } v[2*d]=h[2*dj]; for(size_t i=0;i<piv.size();i++) if(v[piv[i]]){ int f=v[piv[i]]; for(int t=0;t<nv;t++) v[t]=md(v[t]-(ll)f*B[i][t]); } Hi.push_back(v);} vector<int> ph; rref(Hi,nv,ph); } }
  
  for(int lead=0;lead<g;lead++){ ll cnt=1; for(int i=lead+1;i<g;i++) cnt*=q; for(ll u=0;u<cnt;u++){ vector<int> v=Cp[lead]; ll w=u; for(int i=lead+1;i<g;i++){ int f=w%q; w/=q; if(f) for(int t=0;t<nv;t++) v[t]=(v[t]+(ll)f*Cp[i][t])%q; }
    if(!Hi.empty()){ Mat H=Hi; H.push_back(v); vector<int> ph; if(rref(H,nv,ph)==(int)Hi.size()) continue; }
    bool zero=true; for(int t=0;t<2*d;t++) if(v[t]) zero=false; if(zero&&(!unf||!v[2*d])) continue;   // fact (K)
    State n=s; if(s.n>=MR){fprintf(stderr,"MR\n");exit(1);} Row&R=n.r[s.n]; memset(&R,0,sizeof R); R.o=k; R.x=x; R.st=s.m+1; R.mom[1]=v[2*d]; for(int j=1;j<k;j++){ ll a=0; for(int b=0;b<d;b++) a+=(ll)v[b]*s.r[I[b]].mom[j]; R.mom[j+1]=a%q*(j+1)%q; }
    for(int b=0;b<d;b++){ R.A[I[b]]=v[b]; R.C[I[b]]=v[d+b]; }
    if(k==Q){ Mat M; for(int i=0;i<n.n+1;i++) if(n.r[i].o>=Q){ vector<int> a(Q); for(int t=0;t<Q;t++) a[t]=n.r[i].mom[t+1]; M.push_back(a);} int dd=M.size(); vector<int> p; if(rref(M,Q,p)<dd) continue;
      n.n=s.n+1; if(scales(n).empty()){ nK++; n.n=s.n; continue; } n.n=s.n; }  // R_Q is faithful on V_Q; all its rows kill K
    for(int c=0;c<s.nc;c++) if(s.cn[c]!=x){ ll a=0; for(int b=0;b<d;b++) a+=(ll)v[d+b]*s.r[I[b]].eps[c]; R.eps[c]=a%q*inv_[md((int)s.cn[c]-x)]%q; }
    if(s.nc>=MC){fprintf(stderr,"MC\n");exit(1);} n.cn[s.nc]=x; n.nc=s.nc+1; R.eps[s.nc]=1;
    if(s.fone){} else if(x){ ll iv=inv_[x]; for(int b=0;b<=s.nw;b++){ ll a=0; for(int e=0;e<d;e++) a+=(ll)v[d+e]*s.r[I[e]].one[b]; R.one[b]=md((b==0?(int)R.mom[1]:0)-a%q)*iv%q; } }
    else { if(s.nw>=MW){fprintf(stderr,"MW\n");exit(1);} n.nw=s.nw+1; R.one[n.nw]=1; }
    n.n=s.n+1; n.m=s.m+1; if(k==4) n.n4--; if(k==5&&Q>5) n.n5--; if(k==6&&Q>6) n.n6--; n.path[n.m]=x+2048*k; emit(n); } } }
// dimension of the solution space (same equations as solve), fixed arrays; used only to reject quickly
static int fastnull(const State&s,int k,int x,bool useone){ int I[MR],d=0; for(int i=0;i<s.n;i++) if(s.r[i].o>=k-1) I[d++]=i; int nv=2*d+1; int E[24][2*MR+1]; int ne=0; for(int j=1;j<k;j++){ int*e=E[ne++]; for(int a=0;a<d;a++){ const Row&R=s.r[I[a]]; int v=(j+1)*R.mom[j]; if(j>1) v-=x*j%q*R.mom[j-1]; v%=q; e[a]=v<0?v+q:v; e[d+a]=R.mom[j]?q-R.mom[j]:0; } e[2*d]=(j==1&&x)?q-x:0; }
  for(int c=0;c<s.nc;c++) if(s.cn[c]==x){ int*e=E[ne++]; for(int a=0;a<d;a++){ e[a]=0; e[d+a]=s.r[I[a]].eps[c]; } e[2*d]=0; }
  if(x==0&&useone&&!s.fone){ int*e=E[ne++]; for(int a=0;a<d;a++){ e[a]=0; int v=s.r[I[a]].one[0]; e[d+a]=v?q-v:0; } e[2*d]=1; }
  int r=0; for(int c=0;c<nv&&r<ne;c++){ int p=-1; for(int i=r;i<ne;i++) if(E[i][c]){p=i;break;} if(p<0) continue; if(p!=r) for(int t=c;t<nv;t++) swap(E[p][t],E[r][t]); int iv=inv_[E[r][c]]; for(int i=r+1;i<ne;i++) if(E[i][c]){ int f=q-(int)((ll)E[i][c]*iv%q); for(int t=c;t<nv;t++) E[i][t]=(E[i][t]+f*E[r][t])%q; } r++; } return nv-r; }
template<class F> static void extend(const State&s,int k,int x,F emit){ 
  if(!(x==1&&k<Q&&s.rel)){ int nt=0; for(int i=0;i<s.n;i++) nt+=s.r[i].o>=k; if(fastnull(s,k,x,s.nw==0)<=nt+(x==0&&s.nw>0&&!s.fone)) return; }   // node 0: without the condition N(t) = sigma eta there is always the solution alpha = sigma = 0

  if(x==0&&s.nw>0&&!s.fone){ // assign all free parameters that occur
    vector<int> I; for(int i=0;i<s.n;i++) if(s.r[i].o>=k-1) I.push_back(i); if(solve(s,k,x,I,false).empty()) return; ll c=1; for(int b=0;b<s.nw;b++) c*=q; for(ll u=0;u<c;u++){ State t=s; ll w=u; for(int b=1;b<=s.nw;b++){ int f=w%q; w/=q; for(int i=0;i<s.n;i++){ t.r[i].one[0]=(t.r[i].one[0]+(ll)f*t.r[i].one[b])%q; t.r[i].one[b]=0; } } t.nw=0; extend1(t,k,x,emit);} return; }
  extend1(s,k,x,emit); }
int main(int ac,char**av){ q=atoi(av[1]); Q=atoi(av[2]); mend=atoi(av[3]); d4=atoi(av[4]); int fix[32]; for(int&v:fix) v=-1; if(const char*e=getenv("FIX")){ int i,v,n; while(sscanf(e,"%d:%d%n",&i,&v,&n)==2){ fix[i]=v; printf("only node %d at stage %d\n",v,i); e+=n; if(*e==',') e++; } }   // FIX="6:30,7:30": restrict nodes (targeted tests only)
  if(ac>6) mergefrom=atoi(av[6]); if(ac>7) labels=atoi(av[7]); inv_[1]=1; for(int i=2;i<q;i++) inv_[i]=(ll)(q-q/i)*inv_[q%i]%q;
  makeK(); printf("K"); for(int j=1;j<=Q;j++) printf(" %d",KQ[j]); printf("\n");
  vector<State> L; 
  if(d4==3){ State s; memset(&s,0,sizeof s); s.m=5; s.n=2; s.nc=2; s.nw=1; s.n4=1; s.n5=Q>5?2:0; s.n6=Q>6?2:0; s.cn[0]=s.cn[1]=1; Row&a=s.r[0]; a.o=3; a.x=1; a.st=4; for(int j=1;j<=3;j++) a.mom[j]=inv_[j+1]; a.eps[0]=1; a.one[1]=1; Row&b=s.r[1]; b.o=4; b.x=1; b.st=5; for(int j=1;j<=4;j++) b.mom[j]=1; b.eps[1]=1; b.one[0]=1; b.A[0]=1; s.path[4]=1+2048*3; s.path[5]=1+2048*4; for(int j=1;j<=4;j++) s.fn[5][j]=1; L.push_back(s); }
  else { // all functionals w on V_4 modulo factors and t -> ct; the node of stage 6 is free: not recorded (superset)
    vector<char> seen((size_t)q*q*q*q,0); for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int c=0;c<q;c++)for(int d=0;d<q;d++){ if(!(a|b)||!(b|c)||!(c|d)) continue; size_t id=((size_t)(a*q+b)*q+c)*q+d; if(seen[id]) continue; for(int g=1;g<q;g++){ int g2=g*g%q,g3=g2*g%q,g4=g3*g%q; for(int f=1;f<q;f++) seen[((size_t)((ll)a*g%q*f%q*q+(ll)b*g2%q*f%q)*q+(ll)c*g3%q*f%q)*q+(ll)d*g4%q*f%q]=1; }
      State s; memset(&s,0,sizeof s); s.m=6; s.n=1; s.nc=0; s.nw=1; s.n4=0; s.n5=2; s.n6=Q>6?2:0; Row&R=s.r[0]; R.o=4; R.x=0; R.st=6; R.mom[1]=a;R.mom[2]=b;R.mom[3]=c;R.mom[4]=d; R.one[1]=1; s.path[6]=2047+2048*4; s.fn[6][1]=a;s.fn[6][2]=b;s.fn[6][3]=c;s.fn[6][4]=d; L.push_back(s);} }
  printf("q %d Q %d d4 %d start states %zu\n",q,Q,d4,L.size());
  while(!L.empty()&&L[0].m<mend){ int m=L[0].m; unordered_map<string,int> seen; unordered_map<string,int> fl; vector<State> Nw; ll raw=0; for(auto&s:L){ vector<int> ks; if(s.n4>0) ks={4}; else { if(Q>5&&s.n5>0) ks.push_back(5); if(Q>6&&s.n6>0) ks.push_back(6); ks.push_back(Q);} 
      for(int k:ks) for(int x=0;x<q;x++) if(fix[m+1]<0||fix[m+1]==x) extend(s,k,x,[&](State&n){ raw++; label(n); if(labels&&n.m==mend){ fprintf(stdout,"H %d",n.lab); for(int i=(d4==3?5:6);i<=n.m;i++) printf(" %d:%d",n.path[i]/2048,n.path[i]%2048); for(int i=(d4==3?5:6);i<=n.m;i++){ printf(" |"); for(int j=1;j<8;j++) printf(" %d",n.fn[i][j]); } printf(" | c"); for(int c:scales(n)) printf(" %d",c); printf("\n"); } prune(n,(n.m==mend?Q:kmin(n))-1); int lo_=kmin(n)-1; bool mg=mergefrom<=n.m&&n.m<mend; string kk=key(n,n.m==mend,mg); if(mg){ auto it=seen.emplace(kk,(int)Nw.size()); if(it.second) Nw.push_back(n); else mergeinto(Nw[it.first->second],n,lo_); } else if(seen.emplace(kk,(int)Nw.size()).second){ Nw.push_back(n); if(n.m<mend) fl[key(n,false,true)]++; } }); }
    L.swap(Nw); map<string,ll> cnt; for(auto&s:L){ string o; for(int i=(d4==3?5:6);i<=s.m;i++) o+=to_string(s.path[i]/2048); cnt[o]++; } printf("stage %d: raw %lld, states %zu, flags %zu, unfaithful calls %lld, killed by K %lld;",m+1,raw,L.size(),fl.size(),nunf,nK); for(auto&e:cnt) printf(" %s:%lld",e.first.c_str(),e.second); printf("\n"); fflush(stdout); }
  FILE*f=fopen(av[5],"w"); for(auto&s:L){ for(int i=(d4==3?5:6);i<=s.m;i++) fprintf(f,"%d:%d ",s.path[i]/2048,s.path[i]%2048); for(int j=Q;j>=Q-1;j--){ Mat M; vector<int> p; for(int i=0;i<s.n;i++) if(s.r[i].o>=j){ vector<int> v(j); for(int t=0;t<j;t++) v[t]=s.r[i].mom[t+1]; M.push_back(v);} int nr=M.size(); rref(M,j,p); fprintf(f,"| %d %zu ",nr,M.size()); for(auto&v:M) for(int a:v) fprintf(f,"%d ",a);} fprintf(f,"| rel %d | c",s.rel); for(int c:scales(s)) fprintf(f," %d",c); fprintf(f,"\n"); } fclose(f); }
