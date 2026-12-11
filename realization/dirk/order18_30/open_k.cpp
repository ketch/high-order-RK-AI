// open_k.cpp (copy of ../lower2/open.cpp with one addition, 2026-12-11): rows of stages whose target order is >= KO (env, default 99 = off)
// must kill K9 = t L_8(t) (see k9.py): one more linear equation r(K9) = 0.  KDEG=8 (env): use instead the polynomial K of
// explicit order 16 (degree 8), for controls with DIAG0=2 (explicit tableaux).  Everything else unchanged.
// open.cpp: random openings of DIRK tableaux (type O) over F_P, built stage by stage from the definitions.  [M]
// Stage 1: a_11 = c_1 = 0, eta = column of ones.  R_k = rows on the stages >= 2 that are orthogonal to F_k.
// "Order" of a stage: the largest k such that it is not a pivot of F_k.  A stage of order k carries a row r_i in R_k that ends at i.
// New stage i of order k, for ALL pairs (a_ii, c_i): r_i = e_i + x, with r_i (C-c_i) = sum be_j r_j, r_i A = a_ii r_i + sum al_j r_j (r_j of order >= k-1),
// and r_i(t^(l+1)) = (l+1) (r_i A)(t^l), 1 <= l < k.  Linear in (x,be,al) for fixed (a_ii,c_i).  One random solution (REP of them) is taken.
// Each opening is tested: the words applied to eta must span all stages (otherwise it is reducible).
// Usage: ./open P SEED SECONDS o2 o3 ... on      environment: NT=1 (type N), TEST=0 (no test (T)), KZERO, PRE, SUB, REP, DIAG0 (list of stages, all diagonal entries 0 from this stage on), DUMP (file), MAXOUT
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <random>
#include <chrono>
#include <algorithm>
#include <map>
#include <set>
using namespace std;
typedef vector<int> V; typedef vector<V> M;
int P; int INV[256]; int KO=99; long K9c[10]={0,1,-44,616,-4004,14014,-28028,32032,-19448,4862}; mt19937_64 rng; double TL; int REP=1; int NT=0; /* NT=1: type N, no origin row; index 0 is a dummy with eta_0 = 0, so stage i of the tableau has index i */ int D0=999; long MAXOUT=1000000000;
auto T0=chrono::steady_clock::now();
double now(){return chrono::duration<double>(chrono::steady_clock::now()-T0).count();}
inline int md(long a){a%=P;return a<0?a+P:a;}
// solve M x = rhs (last column rhs). returns false if inconsistent; part = random solution; dimension in dim
bool solve(vector<V>&A,int n,V&x,int&dim){
  int r=0; vector<int> piv; int m=A.size();
  for(int c=0;c<n&&r<m;c++){int i=r;while(i<m&&!A[i][c])i++; if(i==m)continue; swap(A[i],A[r]); int iv=INV[A[r][c]]; if(iv!=1)for(int k=c;k<=n;k++)A[r][k]=A[r][k]*iv%P;
    for(int t=r+1;t<m;t++)if(A[t][c]){int f=P-A[t][c];for(int k=c;k<=n;k++)A[t][k]=(A[t][k]+f*A[r][k])%P;} piv.push_back(c);r++;}
  for(int t=r;t<m;t++)if(A[t][n])return false;
  dim=n-r; x.assign(n,0); vector<char> isp(n,0); for(int c:piv)isp[c]=1; for(int c=0;c<n;c++)if(!isp[c])x[c]=rng()%P;
  for(int i=r-1;i>=0;i--){long s=A[i][n]; for(int k=piv[i]+1;k<n;k++)s-=A[i][k]*x[k]; x[piv[i]]=md(s);} return true;}
struct St{ int n; M A; V c; vector<V> r; V ord; V a; };   // stages 0..n-1 (0 = stage 1), r[i] row of stage i (r[0] unused)
int rankspan(const St&s){ // dimension of the span of all words applied to eta
  int n=s.n; vector<V> B(n); vector<V> q; q.push_back(V(n,1)); if(NT)q[0][0]=0; int rk=0;
  while(!q.empty()){ V v=q.back();q.pop_back(); V w=v; bool isnew=false;
    for(int i=0;i<n;i++)if(w[i]){ if(B[i].empty()){int iv=INV[w[i]];for(auto&t:w)t=t*iv%P;B[i]=w;rk++;isnew=true;break;} int f=P-w[i]; for(int k=i;k<n;k++)w[k]=(w[k]+f*B[i][k])%P; }
    if(isnew){ V x(n),y(n); for(int i=0;i<n;i++){long t=0;for(int j=0;j<=i;j++)t+=s.A[i][j]*w[j];x[i]=t%P;y[i]=s.c[i]*w[i]%P;} q.push_back(x);q.push_back(y);} }
  return rk;}
vector<int> dims(const St&s,int km,vector<vector<int>>*piv=0){ // dims of F_k from the definition
  int n=s.n; map<int,V> B; vector<V> nw; vector<int> d; 
  auto mulA=[&](const V&v){V x(n);for(int i=0;i<n;i++){long t=0;for(int j=0;j<=i;j++)t+=s.A[i][j]*v[j];x[i]=t%P;}return x;};
  for(int k=1;k<=km;k++){ V x(n);for(int i=0;i<n;i++){int t=1;for(int l=0;l<k-1;l++)t=t*s.c[i]%P;x[i]=t;} if(NT)x[0]=0; V y=mulA(x); for(int i=0;i<n;i++)y[i]=md(y[i]-(long)s.c[i]*x[i]%P*INV[k%P]);
    vector<V> cand; cand.push_back(y); for(auto&v:nw){cand.push_back(mulA(v));V z=v;for(int i=0;i<n;i++)z[i]=z[i]*s.c[i]%P;cand.push_back(z);} nw.clear();
    for(auto w:cand){ for(int i=0;i<n;i++)if(w[i]){ auto it=B.find(i); if(it==B.end()){int iv=INV[w[i]];for(auto&t:w)t=t*iv%P;B[i]=w;nw.push_back(w);break;} int f=P-w[i]; for(int l=i;l<n;l++)w[l]=(w[l]+f*it->second[l])%P; } }
    d.push_back(B.size()); if(piv){vector<int>p;for(auto&z:B)p.push_back(z.first+1);piv->push_back(p);} }
  return d;}
int Kdim(const St&s,int k,int m){ // dim K_k(m): rows r_j, j <= m, of order >= k, that act as 0 on V_k; m counts stages from 1
  vector<V> B; int bad=0; int top=k+NT; for(int i=1;i<m&&i<s.n;i++)if(s.ord[i]>=k){ V w(k+2,0); for(int j=1;j<=i;j++)if(s.r[i][j]){int t=1;if(NT)w[k+1]=(w[k+1]+s.r[i][j])%P;for(int l=1;l<=k;l++){t=t*s.c[j]%P;w[l]=(w[l]+t*s.r[i][j])%P;}}
    for(auto&b:B){int p=b[0];if(w[p]){int f=P-w[p];for(int l=1;l<=top;l++)w[l]=(w[l]+f*b[l])%P;}} int p=1;while(p<=top&&!w[p])p++; if(p>top){bad++;continue;} int iv=INV[w[p]];for(int l=1;l<=top;l++)w[l]=w[l]*iv%P;w[0]=p;B.push_back(w);} return bad;}
vector<pair<int,int>> need;   // KZERO="k:m,k:m,...": only openings with K_k(m) = 0
// null space (as rows) of the rows in B, n columns
vector<V> nullsp(vector<V> A,int n){ int r=0; vector<int> piv; int m=A.size();
  for(int c=0;c<n&&r<m;c++){int i=r;while(i<m&&!A[i][c])i++; if(i==m)continue; swap(A[i],A[r]); int iv=INV[A[r][c]]; for(int k=0;k<n;k++)A[r][k]=A[r][k]*iv%P;
    for(int t=0;t<m;t++)if(t!=r&&A[t][c]){int f=P-A[t][c];for(int k=0;k<n;k++)A[t][k]=(A[t][k]+f*A[r][k])%P;} piv.push_back(c);r++;}
  vector<char> isp(n,0);for(int c:piv)isp[c]=1; vector<V> out; for(int f=0;f<n;f++)if(!isp[f]){V x(n,0);x[f]=1;for(int i=0;i<r;i++)x[piv[i]]=md(-A[i][f]);out.push_back(x);} return out;}
vector<V> Upoly(const St&s,int k){ // U_k(m), m = all stages of s: polynomials sum_l y_l t^l (l = 1..k, index l-1) killed by the rows of order >= k
  vector<V> R; int K=k+NT; for(int i=1;i<s.n;i++)if(s.ord[i]>=k){ V w(K,0); for(int j=1;j<=i;j++)if(s.r[i][j]){int t=NT?1:s.c[j];for(int l=0;l<K;l++){w[l]=(w[l]+t*s.r[i][j])%P;t=t*s.c[j]%P;}} R.push_back(w);} return nullsp(R,K);}
bool express(const vector<V>&B,const V&y,V&co){ // y = sum co_i B_i, B from nullsp: the free column of B_i is its last nonzero entry equal to 1 ... solved directly
  int b=B.size(),n=y.size(); vector<V> S; for(int l=0;l<n;l++){V q(b+1,0);for(int i=0;i<b;i++)q[i]=B[i][l];q[b]=y[l];S.push_back(q);} int d; return solve(S,b,co,d)&&d==0;}
// Test (T) for DIRK: F_k is exhausted (all its pivots are among the stages of s).  A later stage with entries (a,c) gives f in U_k^* with
//   f(t y) = c f(y), f(J y) = a f(y) + g(y), g in the span of the functionals of earlier later stages, y in U_(k-1).  They must span U_k^*.
// Returns dim U_k - dim closure.
int defect(const St&s,int k){ auto U=Upoly(s,k), W=Upoly(s,k-1); int u=U.size(), w=W.size(); if(!u)return 0;
  // matrices: inclusion I, T, Jm : W -> U in the bases
  vector<V> I,T,Jm; int K=k+NT; for(auto&y:W){ V a(K,0),b(K,0),c(K,0),co; for(int l=0;l<K-1;l++){a[l]=y[l];b[l+1]=y[l];c[l+1]=y[l]*INV[(l+2-NT)%P]%P;} 
    if(!express(U,a,co)){printf("BUG incl\n");exit(1);} I.push_back(co); if(!express(U,b,co)){printf("BUG t k=%d\n",k);exit(1);} T.push_back(co); if(!express(U,c,co)){printf("BUG J\n");exit(1);} Jm.push_back(co);}
  vector<V> G; // functionals (length u), independent
  auto rk=[&](vector<V> B){ return (int)(u-nullsp(B,u).size()); }; int cur=0;
  while(true){ vector<V> add=G; 
    for(int a=0;a<P;a++)for(int c=0;c<P;c++){ int g=G.size(); vector<V> S; // unknown f(u), ga(g)
      for(int i=0;i<w;i++){ V q(u+g,0),z(u+g,0); for(int j=0;j<u;j++){q[j]=md(T[i][j]-(long)c*I[i][j]); z[j]=md(Jm[i][j]-(long)a*I[i][j]);} for(int h=0;h<g;h++){long t=0;for(int j=0;j<u;j++)t+=G[h][j]*I[i][j]; z[u+h]=md(-t);} S.push_back(q);S.push_back(z);}
      for(auto&x:nullsp(S,u+g))add.push_back(V(x.begin(),x.begin()+u)); if((int)add.size()>3*u+g){ // compress
        vector<V> B; int r=0; for(auto&x:add){B.push_back(x); int q=rk(B); if(q>r)r=q; else B.pop_back();} add=B; if(r==u)return 0; } }
    vector<V> B; int r=0; for(auto&x:add){B.push_back(x); int q=rk(B); if(q>r)r=q; else B.pop_back();}
    if(r==cur||r==u)return u-r; cur=r; G=B; } }
V target; vector<long> reach; int TEST=1; map<string,long> rej;
bool tail_ok(const St&s,int lev){ // lev = index in target of the next stage; all k that are exhausted now but not before
  if(!TEST)return true; int km=*max_element(target.begin(),target.end()); int last=target[lev-1];
  for(int k=4;k<=km;k++){ bool ex=true; for(size_t i=lev;i<target.size();i++)if(target[i]<k)ex=false; if(!ex)continue; 
    int d=defect(s,k); if(d){ rej["k="+to_string(k)+" at stage "+to_string(s.n)+" defect "+to_string(d)]++; return false; } } (void)last; return true; }
 long outc=0; FILE*dump=0; map<string,long> pats; 
void print(const St&s){ string pat; for(int i=1;i<s.n;i++){pat+=to_string(s.ord[i]);pat+=s.a[i]?"* ":" ";} pat+=" K:"; for(int k=3;k<=8;k++){int m=s.n;while(m>1&&Kdim(s,k,m))m--; pat+=to_string(m)+" ";} 
  if(!pats[pat]++ ){ auto d=dims(s,12>P-1?P-1:12); printf("pattern %s dims",pat.c_str()); for(int x:d)printf(" %d",x); printf("\n  c"); for(int x:s.c)printf(" %d",x); printf("\n  a"); for(int x:s.a)printf(" %d",x); printf("   t=%.1f\n",now()); fflush(stdout);} 
  if(dump){ fprintf(dump,"%d %d\n",P,s.n); for(int i=0;i<s.n;i++){for(int j=0;j<=i;j++)fprintf(dump,"%d ",s.A[i][j]);fprintf(dump,"\n");} for(int x:s.c)fprintf(dump,"%d ",x); fprintf(dump,"\n"); fflush(dump);} }
bool origin(const St&s){ // type N: is there a row u != 0 with uA = 0 and uC = 0 (an origin row)?
  vector<V> S; int n=s.n; for(int j=1;j<n;j++){ V q(n-1,0); for(int i=j;i<n;i++)q[i-1]=s.A[i][j]; S.push_back(q); V z(n-1,0); z[j-1]=s.c[j]; S.push_back(z);} return !nullsp(S,n-1).empty(); }
// all pairs (a_ii, c_i), up to REP random solutions for each; calls f(new opening)
template<class F> bool children(const St&s,int k,F f){ int n=s.n; vector<int> use; int Nk=0; for(int j=1;j<n;j++){if(s.ord[j]>=k-1)use.push_back(j); if(s.ord[j]>=k)Nk++;} int u=use.size();
  vector<V> pw(k+1,V(n)); for(int j=0;j<n;j++){int t=1;for(int l=0;l<=k;l++){pw[l][j]=t;t=t*s.c[j]%P;}}
  vector<V> mom(u,V(k+1)); for(int i=0;i<u;i++)for(int l=0;l<=k;l++){long t=0;for(int j=1;j<n;j++)t+=s.r[use[i]][j]*pw[l][j];mom[i][l]=t%P;}
  vector<int> pairs; for(int a=0;a<P;a++){ if(a&&n+1>=D0)break; for(int c=0;c<P;c++)if(n>1||c==1)pairs.push_back(a*P+c);} shuffle(pairs.begin(),pairs.end(),rng);   // scaling: c_2 = 1
  for(int pc:pairs){ int a=pc/P,c=pc%P;
    vector<int> eqn; for(int j=1;j<n;j++)if(s.c[j]==c)eqn.push_back(j); int e=eqn.size(); int N=2*u+e;   // unknowns be(u), al(u), x at the stages with node c
    vector<V> S0; for(int l:eqn){V q(N+1,0);for(int i=0;i<u;i++)q[i]=s.r[use[i]][l];S0.push_back(q);}
    vector<V> X(u,V(n,0)); for(int i=0;i<u;i++)for(int j=1;j<n;j++)if(s.c[j]!=c)X[i][j]=s.r[use[i]][j]*INV[md(s.c[j]-c)]%P;
    vector<V> xm(u,V(k+1)); for(int i=0;i<u;i++)for(int l=0;l<=k;l++){long t=0;for(int j=1;j<n;j++)t+=X[i][j]*pw[l][j];xm[i][l]=t%P;}
    V cp(k+1);{int t=1;for(int l=0;l<=k;l++){cp[l]=t;t=t*c%P;}}
    for(int l=NT?0:1;l<k;l++){ V q(N+1,0); int f=(l+1)*a%P; for(int i=0;i<u;i++){q[i]=md(xm[i][l+1]-(long)f*xm[i][l]); q[u+i]=md(-(long)(l+1)*mom[i][l]);}
      for(int h=0;h<e;h++)q[2*u+h]=md(pw[l+1][eqn[h]]-(long)f*pw[l][eqn[h]]); q[N]=md(-cp[l+1]+(long)f*cp[l]); S0.push_back(q);}
    if(k>=KO){ V q(N+1,0); auto Kv=[&](int x){long r=0,pw=1;for(int l=1;l<=9;l++){pw=pw*x%P;r=(r+md(K9c[l])*pw)%P;}return (int)r;};
      for(int i=0;i<u;i++){long tt=0;for(int j=1;j<n;j++)tt+=(long)X[i][j]*Kv(s.c[j]);q[i]=tt%P;} for(int h=0;h<e;h++)q[2*u+h]=Kv(s.c[eqn[h]]); q[N]=md(-Kv(c)); S0.push_back(q);}
    for(int rep=0;rep<REP;rep++){ auto S=S0; V x; int dim=0; if(!solve(S,N,x,dim))break;
      St t=s; t.n=n+1; t.c.push_back(c); t.a.push_back(a); t.ord.push_back(k);
      V r(n+1,0); r[n]=1; for(int i=0;i<u;i++)if(x[i])for(int j=1;j<n;j++)r[j]=(r[j]+x[i]*X[i][j])%P; for(int h=0;h<e;h++)r[eqn[h]]=(r[eqn[h]]+x[2*u+h])%P;
      V An(n+1,0); for(int j=1;j<=n;j++)An[j]=a*r[j]%P; for(int i=0;i<u;i++)if(x[u+i])for(int j=1;j<n;j++)An[j]=(An[j]+x[u+i]*s.r[use[i]][j])%P;
      for(int l=1;l<n;l++)if(r[l])for(int j=1;j<=l;j++)An[j]=md(An[j]-(long)r[l]*s.A[l][j]);
      long sm=0;for(int j=1;j<=n;j++)sm+=An[j]; An[0]=NT?0:md(c-sm);
      t.A.push_back(An); for(auto&w:t.A)w.resize(n+1,0); for(auto&w:t.r)w.resize(n+1,0); t.r.push_back(r);
      bool good=true; for(auto&q:need)if(q.second==n+1&&Kdim(t,q.first,q.second))good=false;
      if(good&&rankspan(t)==n+1-NT&&!(NT&&origin(t)) && !f(t))return false;
      if(dim<=Nk)break; } }
  return true;}
bool rec(St&s,int lev){ if(now()>TL)return false;
  if(lev==(int)target.size()){ outc++; print(s); return outc<MAXOUT; }
  return children(s,target[lev],[&](St&t){ if(!tail_ok(t,lev+1))return true; reach[lev]++; return rec(t,lev+1);});}
int main(int ac,char**av){ P=atoi(av[1]); rng.seed(atol(av[2])); double tl=atof(av[3]); for(int i=4;i<ac;i++)target.push_back(atoi(av[i])); reach.assign(target.size(),0);
  if(getenv("REP"))REP=atoi(getenv("REP")); if(getenv("KO"))KO=atoi(getenv("KO")); if(getenv("KDEG")&&atoi(getenv("KDEG"))==8){long k8[10]={0,1,-35,385,-1925,5005,-7007,5005,-1430,0}; for(int l=0;l<10;l++)K9c[l]=k8[l];} if(getenv("NT"))NT=atoi(getenv("NT")); if(getenv("TEST"))TEST=atoi(getenv("TEST")); if(getenv("DIAG0"))D0=atoi(getenv("DIAG0")); if(getenv("MAXOUT"))MAXOUT=atol(getenv("MAXOUT")); if(getenv("DUMP"))dump=fopen(getenv("DUMP"),"w");
  if(getenv("KZERO")){string z=getenv("KZERO");size_t p=0;while(p<z.size()){int k,m,c=0;sscanf(z.c_str()+p,"%d:%d%n",&k,&m,&c);need.push_back({k,m});p+=c+1;}}
  int PRE=getenv("PRE")?atoi(getenv("PRE")):6; double sub=getenv("SUB")?atof(getenv("SUB")):1;      // PRE stages are chosen at random, then at most SUB seconds of depth-first search
  for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)INV[a]=b;
  St s; s.n=1; s.A=M(1,V(1,0)); s.c=V(1,0); s.a=V(1,0); s.ord=V(1,99); s.r.push_back(V(1,0));
  while(now()<tl&&outc<MAXOUT){ St t=s; int lev=0; 
    for(;lev<PRE;lev++){ vector<St> ch; children(t,target[lev],[&](St&x){ch.push_back(x);return true;}); shuffle(ch.begin(),ch.end(),rng); while(!ch.empty()&&!tail_ok(ch.back(),lev+1))ch.pop_back(); if(ch.empty())break; t=ch.back(); }
    if(lev<PRE)continue; TL=min(tl,now()+sub); rec(t,lev); }
  printf("P=%d time %.0f complete openings %ld; stages reached:",P,now(),outc); for(size_t i=0;i<target.size();i++)printf(" %d(%d):%ld",(int)i+2,target[i],reach[i]);
  printf("\npatterns (order of stage 2,3,...; * = diagonal entry not 0; K: for k = 3..8 the largest m with K_k(m) = 0):\n"); for(auto&p:pats)printf("  %6ld  %s\n",p.second,p.first.c_str()); printf("rejected by test (T):\n"); for(auto&p:rej)printf("  %6ld  %s\n",p.second,p.first.c_str()); }
