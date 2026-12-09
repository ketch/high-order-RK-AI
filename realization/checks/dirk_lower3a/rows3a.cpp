// rows3a.cpp: Lemma 6 of dirk/lower3 in an abstract model over F_P (own program).
// Z = V_k(s): rows given by their entries at the last stages (so Z = F_P^m), D = diag(nodes).  Y = V_(k+1)(s): basis y_i with images y_iA in Z.
// Y2 = V_(k+2)(s): y in Y2 has yA, yD in Y and yDA = yAD+yA^2.  A is injective on Y (fact (d)).  No moments are used.
// Prefix (letters a, b, c): a, b stages at random (b-stages may be implicit; IMPL=0: explicit); c-stages from the linear system below.
// After the prefix: search of all nodes c and of solutions (all if there are few, otherwise random ones) for further c-stages, which are explicit.
//   new row f = (v,1), fA = w in Y, f(D-c) = v(D-c) = s0 in Y, s0A = w(D-c)+wA, w not in YA.
// usage: rows3a P PREFIX SECONDS SEED [noinj | noz]     noinj: w may be in YA, but not w = 0;  noz: without the identity for yDA
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <random>
#include <ctime>
#include <string>
using namespace std; typedef vector<int> V;
static int P, inv[128], IMPL=1; static bool NOINJ=false, NOZ=false; static mt19937_64 rng;
static int md(long x){x%=P; return x<0?x+P:x;} static int rnd(int n){return rng()%n;}
static int rankOf(vector<V> M){int r=0,n=M.empty()?0:M[0].size(); for(int c=0;c<n&&r<(int)M.size();c++){int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0)continue; swap(M[p],M[r]); int q=inv[M[r][c]]; for(int i=r+1;i<(int)M.size();i++) if(M[i][c]){int f=md(-(long)M[i][c]*q); for(int j=c;j<n;j++)M[i][j]=md(M[i][j]+(long)f*M[r][j]);} r++;} return r;}
static vector<V> nullsp(vector<V> M,int n){ vector<int> pc; int r=0; for(int c=0;c<n&&r<(int)M.size();c++){int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0)continue; swap(M[p],M[r]); int q=inv[M[r][c]]; for(int j=0;j<n;j++)M[r][j]=md((long)M[r][j]*q); for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){int f=P-M[i][c]; for(int j=0;j<n;j++)M[i][j]=md(M[i][j]+(long)f*M[r][j]);} pc.push_back(c); r++;}
  vector<V> K; vector<char> isp(n,0); for(int c:pc)isp[c]=1; for(int c=0;c<n;c++) if(!isp[c]){V v(n,0); v[c]=1; for(int i=0;i<r;i++) v[pc[i]]=md(-M[i][c]); K.push_back(v);} return K;}
struct St{int m; V d; vector<V> y,ya; vector<int> two;};   // two[i]: y_i in V_(k+2)
static bool inj(const St&s){ return s.y.empty()||rankOf(s.ya)==(int)s.ya.size(); }
static void pad(St&s){ s.m++; for(auto&v:s.y)v.push_back(0); for(auto&v:s.ya)v.push_back(0); }
static void addA(St&s){ pad(s); s.d.push_back(rnd(P)); }
static bool addB(St&s){ pad(s); int m=s.m; s.d.push_back(rnd(P)); V f(m),g(m); for(int j=0;j<m-1;j++){f[j]=rnd(P);g[j]=rnd(P);} if(rnd(2)) for(int j=0;j<m-1;j++) if(rnd(2)) f[j]=0; f[m-1]=1; g[m-1]=IMPL?rnd(P):0; s.y.push_back(f); s.ya.push_back(g); s.two.push_back(0); return inj(s); }
// solutions (v,w) for node c, as states
static vector<pair<V,V>> sol(const St&s,int c){ int m=s.m,n=s.y.size(),N=m+2*n; vector<V> E; for(int j=0;j<m;j++){V e(N,0); e[j]=md(s.d[j]-c); for(int i=0;i<n;i++) e[m+i]=md(-s.y[i][j]); E.push_back(e);}
  if(!NOZ) for(int j=0;j<m;j++){V e(N,0); for(int i=0;i<n;i++){ e[m+i]=s.ya[i][j]; e[m+n+i]=md(-((long)s.y[i][j]*md(s.d[j]-c)+s.ya[i][j])); } E.push_back(e);}
  vector<pair<V,V>> R; for(auto&k:nullsp(E,N)){ V v(k.begin(),k.begin()+m),w(m,0); for(int i=0;i<n;i++) for(int j=0;j<m;j++) w[j]=md(w[j]+(long)k[m+n+i]*s.y[i][j]); R.push_back({v,w}); } return R; }
static bool tryC(const St&s,int c,const V&v,const V&w,St&t){ bool z=true; for(int x:w) if(x) z=false; if(z) return false; t=s; pad(t); t.d.push_back(c); V f=v,g=w; f.push_back(1); g.push_back(0); t.y.push_back(f); t.ya.push_back(g); t.two.push_back(1); return NOINJ||inj(t); }
static void comb(const vector<pair<V,V>>&R,const V&co,V&v,V&w){ int m=R[0].first.size(); v.assign(m,0); w.assign(m,0); for(size_t i=0;i<R.size();i++) if(co[i]) for(int j=0;j<m;j++){v[j]=md(v[j]+(long)co[i]*R[i].first[j]); w[j]=md(w[j]+(long)co[i]*R[i].second[j]);} }
static int best=0, LIM=14; static long cnt[64], cut=0; static St bestS; static double T0,TL; static int budget;
static double now(){return clock()/(double)CLOCKS_PER_SEC;}
static void dfs(const St&s){ cnt[s.m]++; if(s.m>best){best=s.m;bestS=s;} if(s.m>=LIM||--budget<0){ if(budget<0)cut++; return; }
  // solutions that come from Y2 (dimension n2) change f by a row of V_(k+2) only
  int n2=0; for(int x:s.two)n2+=x;
  for(int c=0;c<P;c++){ auto R=sol(s,c); int q=R.size(); if(q<=n2) continue; 
    int tries=3*(q-n2); for(int t=0;t<tries;t++){ V co(q); for(auto&x:co)x=rnd(P); if(t<q){for(auto&x:co)x=0; co[t]=1;} V v,w; comb(R,co,v,w); St u; if(tryC(s,c,v,w,u)) dfs(u); if(budget<0) return; } } }
int main(int argc,char**argv){ P=atoi(argv[1]); string pre=argv[2]; TL=atof(argv[3]); rng.seed(atoi(argv[4])); if(argc>5){NOINJ=!strcmp(argv[5],"noinj");NOZ=!strcmp(argv[5],"noz");} if(getenv("IMPL"))IMPL=atoi(getenv("IMPL"));
  for(int i=1;i<P;i++)for(int j=1;j<P;j++) if(i*j%P==1)inv[i]=j; T0=now(); long samples=0,ok=0;
  while(now()-T0<TL){ samples++; St s; s.m=0; bool good=true; for(char ch:pre){ if(ch=='a')addA(s); else if(ch=='b'){ if(!addB(s)){good=false;break;} } else { bool f=false; int c0=rnd(P); for(int z=0;z<P&&!f;z++){int c=(c0+z)%P; auto R=sol(s,c); if(R.empty())continue; for(int t=0;t<4&&!f;t++){V co(R.size()); for(auto&x:co)x=rnd(P); V v,w; comb(R,co,v,w); St u; if(tryC(s,c,v,w,u)){s=u;f=true;}} } if(!f){good=false;break;} } }
    if(!good) continue; ok++; budget=3000; dfs(s); }
  printf("P=%d prefix=%s impl=%d %s: %ld samples, %ld prefixes, searches cut off %ld, largest number of rows %d; states by rows:",P,pre.c_str(),IMPL,argc>5?argv[5]:"",samples,ok,cut,best); for(int i=pre.size();i<64;i++) if(cnt[i]) printf(" %d:%ld",i,cnt[i]); printf("\n");
  printf("   example: nodes"); for(int x:bestS.d)printf(" %d",x); printf("; diagonal entries of the rows of Y:"); for(size_t i=0;i<bestS.y.size();i++){int l=-1; for(int j=0;j<bestS.m;j++) if(bestS.y[i][j]) l=j; printf(" %d",md((long)bestS.ya[i][l]*inv[bestS.y[i][l]]));} printf("\n"); }
