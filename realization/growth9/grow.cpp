// grow.cpp   P D4 KM MMAX CAP SEED [DUMP]        openings with prescribed dimensions d_k = dim F_k, modulo a prime P (own code)
// Every stage i >= 2 has one row r_i (last entry at stage i) of maximal order o_i: r_i is orthogonal to F_(o_i). The rows r_i with o_i >= k, i <= m
// are a basis of R_k(m), and d_k = #{i : o_i < k}.  r_i A = sum al_ij r_j, r_i C = c_i r_i + sum be_ij r_j, with o_j >= o_i-1, j < i.
// New stage with node x and order >= k: (l,s,w), l and s in R_(k-1)(m-1), s = 0 at the stages with node x, r_q = s_q/(c_q-x) elsewhere,
//   w = sum of the entries at stages with node x, and (i+1) l(t^i) = r(t^(i+1)), i = 1..k-1. Modulo the rows of R_k(m-1). A itself is not needed.
// Levels: all openings with m stages, merged by the functionals of R_k(m), k = 4..KM ("visible" data), at most CAP random representatives for each.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <unordered_map>
#include <string>
#include <random>
#include <algorithm>
#include <cassert>
using namespace std; typedef unsigned char u8; typedef vector<int> V; typedef vector<V> M;
const int N=28; int P,KM,D4,CAP; int D[20]; int INV[300]; mt19937_64 rng; long sampled=0;
inline int md(long a){a%=P; return a<0?a+P:a;}
int rref(M&A,int n,V&piv){ int r=0; piv.clear(); for(int c=0;c<n&&r<(int)A.size();c++){ int i=r; while(i<(int)A.size()&&!A[i][c]) i++; if(i==(int)A.size()) continue; swap(A[i],A[r]);
    int k=INV[A[r][c]]; if(k!=1) for(int j=c;j<n;j++) A[r][j]=A[r][j]*k%P; for(int s=0;s<(int)A.size();s++) if(s!=r&&A[s][c]){ int q=P-A[s][c]; for(int j=c;j<n;j++) A[s][j]=(A[s][j]+q*A[r][j])%P; } piv.push_back(c); r++; } A.resize(r); return r; }
M null(M A,int n){ V p; rref(A,n,p); M out; vector<char> is(n,0); for(int x:p) is[x]=1; for(int f=0;f<n;f++) if(!is[f]){ V v(n,0); v[f]=1; for(size_t r=0;r<p.size();r++) v[p[r]]=md(-A[r][f]); out.push_back(v);} return out; }
// stages are numbered from 2: index q = stage-2
struct St{ u8 m; u8 c[N],o[N]; u8 r[N][N],al[N][N],be[N][N]; u8 mu[N][13]; };      // m = number of rows; mu[i][j] = r_i(t^j)
int pw(int x,int e){ int r=1; while(e--) r=r*x%P; return r; }
// solution space S_x^(k) in coordinates (la over all rows, si over all rows, w): vectors of length 2m+1
M solve(const St&s,int k,int x){ int m=s.m; V idx; for(int j=0;j<m;j++) if(s.o[j]>=k-1) idx.push_back(j); int h=idx.size(),n=2*h+1; M E;
  for(int q=0;q<m;q++) if(s.c[q]==x){ V e(n,0); bool nz=false; for(int a=0;a<h;a++){ e[h+a]=s.r[idx[a]][q]; nz|=e[h+a]; } if(nz) E.push_back(e); }
  vector<V> dv(h,V(k+1,0)); for(int a=0;a<h;a++){ const u8*r=s.r[idx[a]]; for(int q=0;q<=idx[a];q++) if(r[q]&&s.c[q]!=x){ int z=r[q]*INV[md(s.c[q]-x)]%P; for(int i=1;i<=k;i++){ z=z*s.c[q]%P; dv[a][i]=(dv[a][i]+z)%P; } } }
  int xp=x; for(int i=1;i<k;i++){ xp=xp*x%P; V e(n,0); for(int a=0;a<h;a++){ e[a]=(i+1)*s.mu[idx[a]][i]%P; e[h+a]=md(-dv[a][i+1]); } e[2*h]=md(-xp); E.push_back(e); }
  M K=null(E,n),o; for(auto&v:K){ V w(2*m+1,0); for(int a=0;a<h;a++){ w[idx[a]]=v[a]; w[m+idx[a]]=v[h+a]; } w[2*m]=v[2*h]; o.push_back(w); } return o; }
M triv(const St&s,int k,int x){ M T; int m=s.m; for(int j=0;j<m;j++) if(s.o[j]>=k){ V w(2*m+1,0); for(int a=0;a<j;a++){ w[a]=s.al[j][a]; w[m+a]=s.be[j][a]; } w[m+j]=md(s.c[j]-x); int z=0; for(int q=0;q<=j;q++) if(s.c[q]==x) z+=s.r[j][q]; w[2*m]=z%P; T.push_back(w); }
  if(x==0){ V w(2*m+1,0); w[2*m]=1; T.push_back(w); } return T; }
// complement of span(T) in span(S)
M compl_(M T,const M&S,int n){ V pv; rref(T,n,pv); M Q; for(auto v:S){ V u=v; for(size_t i=0;i<T.size();i++) if(u[pv[i]]){ int f=P-u[pv[i]]; for(int j=0;j<n;j++) u[j]=(u[j]+f*T[i][j])%P; } bool nz=false; for(int z:u) nz|=z; if(nz){ Q.push_back(v); T.push_back(u); rref(T,n,pv); } } return Q; }
bool inspan(M T,const V&v,int n){ V pv; int r=rref(T,n,pv); T.push_back(v); return rref(T,n,pv)==r; }
St add(const St&s,int x,const V&v,int ord){ St t=s; int m=s.m; t.m=m+1; assert(m+1<N); t.c[m]=x; t.o[m]=ord; bool has=false; int q1=-1; for(int q=0;q<m;q++) if(s.c[q]==x&&!has){ has=true; q1=q; }
  int sc; for(int q=0;q<N;q++) t.r[m][q]=t.al[m][q]=t.be[m][q]=0; int w=v[2*m];
  for(int q=0;q<m;q++){ long z=0; for(int j=q;j<m;j++) z+=v[m+j]*s.r[j][q]; z%=P; if(s.c[q]==x) assert(z==0); else t.r[m][q]=z*INV[md(s.c[q]-x)]%P; }
  if(x==0) sc=1; else if(w) sc=w; else { assert(has); sc=1; t.r[m][q1]=P-1; } t.r[m][m]=sc;
  for(int j=0;j<m;j++){ t.al[m][j]=v[j]; t.be[m][j]=v[m+j]; }
  for(int i=0;i<13;i++) t.mu[m][i]=0; for(int q=0;q<=m;q++){ int z=t.r[m][q]; for(int i=1;i<13;i++){ z=z*t.c[q]%P; t.mu[m][i]=(t.mu[m][i]+z)%P; } } return t; }
int need(const St&s){ int k=0; for(int j=1;j<=KM;j++){ int ct=0; for(int i=0;i<s.m;i++) ct+=s.o[i]<j; assert(ct<=D[j]); if(ct==D[j]) k=j; } return k; }
M fun(const St&s,int k){ M A; V pv; for(int j=0;j<s.m;j++) if(s.o[j]>=k){ V v(k); for(int i=1;i<=k;i++) v[i-1]=s.mu[j][i]; A.push_back(v); } rref(A,k,pv); return A; }
// TAIL TEST T_k, for an opening that contains all pivots of F_k: the columns of E_j (j <= k) that vanish on the opening are determined by their polynomials
// U_j, and A, C act on them as J, t: U_(k-1) -> U_k. A later stage with node x gives f in U_k^* with f((t-x)y) = 0 and f(Jy) in the span of the earlier f, y in U_(k-1).
// The test fails if the f that can be obtained in this way (nodes in F_P) do not span U_k^*.
bool tail(const St&s,int k){ M Uk=null(fun(s,k),k); int u=Uk.size(); if(!u) return true; M Um=null(fun(s,k-1),k-1); int h=Um.size(); if(!h) return true;
  V pv; rref(Uk,k,pv); auto co=[&](const V&f){ V c(u); V g=f; for(int i=0;i<u;i++){ c[i]=f[pv[i]]; } for(int j=0;j<k;j++){ long z=0; for(int i=0;i<u;i++) z+=c[i]*Uk[i][j]; if(md(z-f[j])){ printf("ERROR: U_k not closed\n"); exit(1);} } return c; };
  M I,T,J; for(auto&y:Um){ V a=y; a.push_back(0); V t(1,0),j(1,0); for(int i=0;i<k-1;i++){ t.push_back(y[i]); j.push_back(y[i]*INV[i+2]%P); } I.push_back(co(a)); T.push_back(co(t)); J.push_back(co(j)); }
  M Phi; while(1){ int d=Phi.size(); M Ne=Phi; for(int x=0;x<P;x++){ int n=u+d; M E; for(int a=0;a<h;a++){ V e(n,0),g(n,0); for(int i=0;i<u;i++){ e[i]=md(T[a][i]-x*I[a][i]); g[i]=J[a][i]; } for(int b=0;b<d;b++){ long z=0; for(int i=0;i<u;i++) z+=Phi[b][i]*I[a][i]; g[u+b]=md(-z); } E.push_back(e); E.push_back(g); }
      for(auto v:null(E,n)){ v.resize(u); Ne.push_back(v); } V p2; rref(Ne,u,p2); } if((int)Ne.size()==u) return true; if((int)Ne.size()==d) return false; Phi=Ne; } }
int full(const St&s,int k){ int ct=0; for(int i=0;i<s.m;i++) ct+=s.o[i]<k; return ct==D[k]; }
string key(const St&s){ string z; for(int k=3;k<=KM;k++){ M A=fun(s,k); z.push_back((char)(200+A.size())); for(auto&v:A) for(int x:v) z.push_back((char)x); } return z; }
string desc(const St&s){ string z="ord "; for(int i=0;i<s.m;i++) z+=to_string(s.o[i]); z+=" u5.. "; for(int k=4;k<=KM;k++) z+=to_string(k-fun(s,k).size())+(k<KM?",":""); return z; }
void dump(FILE*f,const St&s){ fprintf(f,"%s | c",desc(s).c_str()); for(int i=0;i<s.m;i++) fprintf(f," %d",s.c[i]); fprintf(f,"\n"); for(int i=0;i<s.m;i++){ fprintf(f,"  r"); for(int j=0;j<=i;j++) fprintf(f," %d",s.r[i][j]); fprintf(f," | al"); for(int j=0;j<i;j++) fprintf(f," %d",s.al[i][j]); fprintf(f," | be"); for(int j=0;j<i;j++) fprintf(f," %d",s.be[i][j]); fprintf(f," | mu"); for(int j=1;j<=KM;j++) fprintf(f," %d",s.mu[i][j]); fprintf(f,"\n"); } fflush(f); }
string pols(const St&s,int k){ string z="U_"+to_string(k)+":"; M U=null(fun(s,k),k); for(auto&v:U) reverse(v.begin(),v.end()); V pv; rref(U,k,pv); for(auto&v:U){ z+=" ("; for(int i=k-1;i>=0;i--) z+=to_string(v[i])+(i?" ":""); z+=")"; } return z; }   // coefficients of t, t^2, ..., t^k
int main(int ac,char**av){ P=atoi(av[1]); D4=atoi(av[2]); KM=atoi(av[3]); int MM=atoi(av[4]); CAP=atoi(av[5]); rng.seed(atoi(av[6])); FILE*df=ac>7?fopen(av[7],"w"):0;
  INV[1]=1; for(int i=2;i<P;i++) INV[i]=(long)(P-P/i)*INV[P%i]%P; int d3[]={0,0,1,2,3,5,7,9,11,13,15,17,19},d4[]={0,0,1,3,4,5,7,9,11,13,15,17,19}; for(int i=0;i<13;i++) D[i]=D4==3?d3[i]:d4[i];
  if(D4==42) D[3]=2; if(getenv("DIMS")){ int i=1; char*p=strtok(getenv("DIMS"),","); while(p){ D[i++]=atoi(p); p=strtok(0,","); } } long TOT=getenv("TOT")?atol(getenv("TOT")):200000; int FROM=getenv("FROM")?atoi(getenv("FROM")):1;
  map<int,int> fix; if(getenv("FIX")){ char*p=strtok(getenv("FIX"),","); while(p){ int a,b; assert(sscanf(p,"%d=%d",&a,&b)==2); fix[a]=b; p=strtok(0,","); } }   // FIX=6=7,7=7: prescribed nodes
  char*ST=getenv("STATE"); bool NT=getenv("NOTAIL");       // STATE=ab: states alpha, beta; STATE=g: gamma
  St s0; memset(&s0,0,sizeof s0); vector<St> L{ s0 };
  for(int m=1;m<MM;m++){ unordered_map<string,pair<long,vector<St>>> H; map<string,pair<long,long>> cn; map<string,long> bad; long tot=0; int cap=m<=3?100000:CAP;
    for(auto&s:L){ int k=need(s); for(int x=0;x<P;x++){ int ns=s.m+2; if(fix.count(ns)&&fix[ns]!=x) continue; if(D4==3){ if(ns==4&&x!=1) continue; if(ns==5&&x!=1) continue; } else if(ns==2&&x!=1) continue;
        int n=2*s.m+1; M S=solve(s,k,x); if(S.empty()) continue; M Q=compl_(triv(s,k,x),S,n); if(Q.empty()) continue; bool has=x==0; for(int q=0;q<s.m;q++) has|=s.c[q]==x;
        vector<V> cl; int e=Q.size(); auto comb=[&](const V&f){ V v(n,0); for(int a=0;a<e;a++) if(f[a]) for(int j=0;j<n;j++) v[j]=(v[j]+f[a]*Q[a][j])%P; if(!has&&!v[2*s.m]) return; cl.push_back(v); };
        if(e==1) comb(V{1}); else if(e==2){ comb(V{0,1}); for(int u=0;u<P;u++) comb(V{1,u}); } else { sampled++; for(int u=0;u<3*P;u++){ V f(e); for(int&z:f) z=rng()%P; comb(f); } }
        vector<M> hi; for(int kk=k+1;kk<=KM;kk++){ M Z=solve(s,kk,x); M T=triv(s,k,x); for(auto&v:T) Z.push_back(v); V pv; rref(Z,n,pv); hi.push_back(Z); }
        for(auto&v:cl){ int o=k; bool zero=false; V vv=v; for(int kk=k+1;kk<=KM;kk++){ if(!inspan(hi[kk-k-1],v,n)) break; o=kk; }
          if(o>k){ // replace v by a representative in S^(o)
            M Z=solve(s,o,x),T=triv(s,k,x); int a=Z.size(),b=T.size(); M E(n,V(a+b+1,0)); for(int i=0;i<n;i++){ for(int j=0;j<a;j++) E[i][j]=Z[j][i]; for(int j=0;j<b;j++) E[i][a+j]=T[j][i]; E[i][a+b]=v[i]; } V pv; rref(E,a+b+1,pv); V y(n,0); for(size_t i=0;i<pv.size();i++){ assert(pv[i]<a+b); if(pv[i]<a) for(int j=0;j<n;j++) y[j]=(y[j]+E[i][a+b]*Z[pv[i]][j])%P; } vv=y; if(!has&&!vv[2*s.m]) { printf("w = 0?\n"); exit(1);} }
          St t=add(s,x,vv,o); for(int i=1;i<o;i++){ long z=0; for(int j=0;j<s.m;j++) z+=vv[j]*s.mu[j][i]; if(md((i+1)*z-t.mu[s.m][i+1])) { printf("ERROR moments\n"); exit(1);} }
          if(ST&&t.m==7&&(fun(t,4).size()==4)!=(ST[0]=='a')) continue;
          tot++; if(!NT){ bool ok=true; for(int kk=6;kk<=KM&&ok;kk++) if(full(t,kk)) ok=tail(t,kk); if(!ok){ bad[desc(t)]++; continue; } } auto&h=H[key(t)]; h.first++; if((int)h.second.size()<cap) h.second.push_back(t); else { long z=rng()%h.first; if(z<cap) h.second[z]=t; } } } }
    L.clear(); for(auto&h:H){ auto&c=cn[desc(h.second.second[0])]; c.first++; c.second+=h.second.first; if(full(h.second.second[0],KM)&&(m+1>=FROM)){ const St&t=h.second.second[0]; printf("  FULL %s c",desc(t).c_str()); for(int i=0;i<t.m;i++) printf(" %d",t.c[i]); printf(" | "); for(int k=5;k<=KM;k++) printf("%s ",pols(t,k).c_str()); printf("\n"); } for(auto&t:h.second.second) L.push_back(t); }
    printf("P %d stages 2..%d: %ld openings, %zu keys, %zu kept%s\n",P,m+1,tot,H.size(),L.size(),(long)L.size()>TOT?" CUT":""); if(m+1>=FROM) for(auto&c:cn) printf("   %-40s keys %ld  openings %ld\n",c.first.c_str(),c.second.first,c.second.second); if(getenv("BAD")) for(auto&c:bad) printf("   tail test failed: %-40s %ld\n",c.first.c_str(),c.second); fflush(stdout);
    if((long)L.size()>TOT){ shuffle(L.begin(),L.end(),rng); L.resize(TOT); } if(df&&m+1>=FROM){ map<string,int> dn; for(auto&t:L) if(dn[desc(t)]++<3) dump(df,t); } if(L.empty()) break; }
  printf("sampled %ld\n",sampled); }
