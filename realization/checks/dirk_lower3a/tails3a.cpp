// tails3a.cpp: Lemmas 1 to 4 of dirk/lower3 over F_P (own program): states (W,W1), dim W1 = dim W+2, W in tF_P[t], built backwards from W = 0.
// A new stage (diagonal entry a, node c) removes y: W = W'+<y>, W1 = W1'+<y>, y not in W1', (t-c)y and (J-a)y in W1'.
// c-stage: the functional (0 on W1', 1 at y) extends to a functional r with r(J u) = a r(u), r(tu) = c r(u) for u in W1; all other new stages are b-stages ("cost" 1).
//   For c-stages all a are tried, so Lemma 1 (a = 0) is tested and not assumed.
// D is diagonalizable: prod (t-c) over the different nodes maps W into W1 of the end (E) modulo lower terms; tested with the matrix of t on W/0 = (W+E)/E.
// Exhausted states (cost 0): closure = all functionals on W1 that (3.1) allows, step by step, all a and c.  Its dimension must be x+2 for a real method.
// environment: CLOSX=x0: closure test for x >= x0 (default 3)
// MODE 2: closure test for all spaces W of dimension MAXCOST with dim Q_1(W) = dim W+2
// usage: tails3a P D MODE(0: W = 0 at the end; 1: a down stage comes next, W = <t^d> at the end, dim E = 3) MAXCOST PART NPARTS [RANDOM n seed]
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <random>
#include <string>
#include <cstring>
#include <ctime>
using namespace std; typedef vector<int> V; static const int L=14; static int P,D,MAXC; static int inv[64];
static int md(long x){x%=P; return x<0?x+P:x;}
struct Sp{ vector<V> b; vector<int> p; V red(V v)const{for(size_t i=0;i<b.size();i++){int f=v[p[i]]; if(f){f=P-f; for(size_t j=0;j<v.size();j++) v[j]=(v[j]+f*b[i][j])%P;}} return v;}
  bool add(V v){v=red(v); int q=-1; for(size_t j=0;j<v.size();j++) if(v[j]){q=j;break;} if(q<0)return false; int f=inv[v[q]]; for(auto&x:v)x=x*f%P; for(auto&w:b) if(w[q]){int g=P-w[q]; for(size_t j=0;j<v.size();j++)w[j]=(w[j]+g*v[j])%P;} b.push_back(v); p.push_back(q); return true;}
  bool has(const V&v)const{for(int x:red(v)) if(x) return false; return true;} int dim()const{return b.size();}
  V co(const V&v)const{V r(b.size()); for(size_t i=0;i<b.size();i++) r[i]=v[p[i]]; return r;} };
static V T(const V&v){V r(L,0); for(int i=0;i+1<L;i++) r[i+1]=v[i]; return r;} static V J(const V&v){V r(L,0); for(int i=0;i+1<L;i++) r[i+1]=v[i]*inv[(i+1)%P]%P; return r;}
static V lc(const V&a,int f,const V&b){V r(a.size()); f=md(f); for(size_t i=0;i<a.size();i++) r[i]=(a[i]+f*b[i])%P; return r;}
static int deg(const V&v){int d=-1; for(int i=0;i<L;i++) if(v[i]) d=i; return d;}
static vector<V> nullrows(const vector<V>&M,int n){ // x with M x = 0
  Sp S; for(auto&r:M) S.add(r); vector<char> is(n,0); for(int q:S.p)is[q]=1; vector<V> K; for(int c=0;c<n;c++) if(!is[c]){V v(n,0); v[c]=1; for(size_t i=0;i<S.b.size();i++) v[S.p[i]]=md(-S.b[i][c]); K.push_back(v);} return K;}
struct Step{int a,c,cost;V y;}; static vector<Step> path; static Sp E;
static bool diagonal(){ int n=path.size(); // prod (t-c) = 0 on span(y)+E mod E
  Sp B; vector<V> M; // coordinates: solve t y_i in terms of y_j, E
  int m=E.dim(); vector<V> cols; for(auto&s:path) cols.push_back(s.y); for(auto&e:E.b) cols.push_back(e); vector<vector<int>> A(n,V(n));
  for(int i=0;i<n;i++){ V ty=T(path[i].y); vector<V> Eq; for(int r=0;r<L;r++){V e(n+m+1); for(int j=0;j<n+m;j++)e[j]=cols[j][r]; e[n+m]=md(-ty[r]); Eq.push_back(e);} auto K=nullrows(Eq,n+m+1); bool f=false; for(auto&k:K) if(k[n+m]){int q=inv[k[n+m]]; for(int j=0;j<n;j++)A[i][j]=k[j]*q%P; f=true;break;} if(!f){printf("internal error\n");exit(1);} }
  vector<char> seen(P,0); vector<V> R(n,V(n,0)); for(int i=0;i<n;i++)R[i][i]=1; for(auto&s:path) if(!seen[s.c]){seen[s.c]=1; vector<V> Q(n,V(n,0)); for(int i=0;i<n;i++)for(int k=0;k<n;k++)if(R[i][k])for(int j=0;j<n;j++)Q[i][j]=md(Q[i][j]+(long)R[i][k]*(A[k][j]-(k==j?s.c:0))); R=Q;} for(auto&r:R)for(int x:r)if(x)return false; return true;}
static bool isC(const Sp&W1p,const V&y,int a,int c){ // U = W1p+<y>; r on U+tU+JU: r = 0 on W1p, r(y) = 1, r(tu) = c r(u), r(Ju) = a r(u).  Consistent?
  // Conditions: r vanishes on W1p, tW1p, JW1p, ty-c y, Jy-a y (the last two are in W1p).  Also r(tJ-Jt-J^2) is automatic on functionals.  Consistent iff y is not in their span.
  Sp S=W1p; for(auto&v:W1p.b){S.add(T(v));S.add(J(v));} return !S.has(y); }
static bool monoIn(const Sp&W,int*consec=0){bool any=false; if(consec)*consec=0; bool prev=false; for(int i=0;i<L;i++){V m(L,0);m[i]=1; bool h=W.has(m); any|=h; if(h&&prev&&consec)*consec=1; prev=h;} return any;}
static int closure(const Sp&W,const Sp&W1){ int n=W1.dim(),x=W.dim(); vector<V> w,j,t; for(auto&v:W.b){w.push_back(W1.co(v)); j.push_back(W1.co(J(v))); t.push_back(W1.co(T(v)));} Sp S; auto ev=[&](const V&f,const V&u){long s=0; for(int i=0;i<n;i++)s+=f[i]*u[i]; return md(s);};
  for(;;){ int m=S.dim(); Sp N=S; for(int a=0;a<P;a++)for(int c=0;c<P;c++){ vector<V> Eq; for(int l=0;l<x;l++){ V e1(n+m,0),e2(n+m,0),e3(n+m,0); for(int i=0;i<n;i++){e1[i]=md(t[l][i]-c*w[l][i]); e2[i]=md(j[l][i]-a*w[l][i]); e3[i]=md(a*a%P*w[l][i]);} for(int q=0;q<m;q++){int gw=ev(S.b[q],w[l]); e2[n+q]=md(-gw); e3[n+q]=md(ev(S.b[q],j[l])+ev(S.b[q],t[l])-(long)md(c-a)*gw);} Eq.push_back(e1);Eq.push_back(e2);Eq.push_back(e3);} 
      for(auto&k:nullrows(Eq,n+m)) N.add(V(k.begin(),k.begin()+n)); } if(N.dim()==m) return m; S=N; } }
static map<string,long> cnt; static long nimpl=0; static double TL=55; static int CLOSX=getenv("CLOSX")?atoi(getenv("CLOSX")):3; static bool stop=false;
static void rec(const Sp&W,const Sp&W1,int cost){ if(clock()/(double)CLOCKS_PER_SEC>TL){stop=true;return;} int x=W.dim(),cs; bool mo=monoIn(W,&cs); char s[99];
  snprintf(s,99,"states  b-stages %d  x=%d",cost,x); cnt[s]++;
  if(cost==0&&x>=CLOSX){ int d=closure(W,W1); bool full=d==x+2; snprintf(s,99,"closure x=%d monomial=%d consecutive=%d full=%d",x,mo,cs,full); cnt[s]++; }
  Sp Q; for(int c=0;c<P;c++){ // y = e/(t-c), e in W1, y in t F[t]
    int n=W1.dim(); vector<V> Eq; {V r(n,0),r1(n,0); for(int i=0;i<n;i++){long q=1,z=0; for(int l=0;l<L;l++){z+=q*W1.b[i][l]; q=q*c%P;} r[i]=md(z); r1[i]=W1.b[i][1];} Eq.push_back(r); if(c==0)Eq.push_back(r1);} vector<V> ys; for(auto&k:nullrows(Eq,n)){V e(L,0); for(int i=0;i<n;i++)e=lc(e,k[i],W1.b[i]); V y(L,0); int r=0; for(int i=L-1;i>=1;i--){r=(e[i]+c*r)%P; y[i-1]=r;} ys.push_back(y);} if(ys.empty())continue;
    for(int a=0;a<P;a++){ vector<V> im; for(auto&y:ys) im.push_back(W1.red(lc(J(y),-a,y))); vector<V> Eq2; for(int l=0;l<L;l++){V e(ys.size()); for(size_t i=0;i<ys.size();i++)e[i]=im[i][l]; Eq2.push_back(e);} Sp S=W; vector<V> nb; for(auto&k:nullrows(Eq2,ys.size())){V y(L,0); for(size_t i=0;i<ys.size();i++)y=lc(y,k[i],ys[i]); V r=W.red(y); if(S.add(y))nb.push_back(r);} 
      int m=nb.size(); if(!m)continue; long tot=1; for(int i=0;i<m;i++)tot*=P; for(long z=1;z<tot;z++){long q=z; int lead=0; V y(L,0); for(int i=0;i<m;i++){int d=q%P;q/=P; if(d&&!lead)lead=d; if(d)y=lc(y,d,nb[i]);} if(lead!=1||deg(y)>D||W1.has(y))continue; bool cst=isC(W1,y,a,c); if(cst&&a)nimpl++; int c2=cost+(cst?0:1);
        // a stage that can be a c-stage is counted as one (cost 0); as a b-stage it would only cost more
        if(c2>MAXC)continue; path.push_back({a,c,c2-cost,y}); if(diagonal()){Sp A=W,B=W1;A.add(y);B.add(y);rec(A,B,c2);} path.pop_back(); if(stop)return; } } } }
int main(int argc,char**argv){ P=atoi(argv[1]);D=atoi(argv[2]);int mode=atoi(argv[3]);MAXC=atoi(argv[4]);long part=atol(argv[5]),np=atol(argv[6]); long nr=argc>8?atol(argv[8]):0; mt19937_64 g(argc>9?atoi(argv[9]):1);
  if(P<=D+3||D+3>=L){printf("range\n");return 1;} for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j; long done=0;
  if(mode==2){ // all W of dimension MAXC in <t,...,t^D> with dim Q_1(W) = dim W+2 (W1 = Q_1(W)), killable or not: closure test of Lemma 3.  Reduced echelon form, pivots = lowest orders
    int x=MAXC; long tot=0,reg=0; for(int mask=0;mask<(1<<D);mask++){ if(__builtin_popcount(mask)!=x)continue; vector<int> pv,fr; for(int i=0;i<D;i++) if(mask>>i&1) pv.push_back(i+1); vector<pair<int,int>> slot; for(int r=0;r<x;r++) for(int i=pv[r]+1;i<=D;i++) if(!(mask>>(i-1)&1)) slot.push_back({r,i}); long n=1; for(size_t i=0;i<slot.size();i++)n*=P;
      for(long z0=part;z0<n;z0+=np){ long z=z0; vector<V> B(x,V(L,0)); for(int r=0;r<x;r++)B[r][pv[r]]=1; for(auto&q:slot){B[q.first][q.second]=z%P;z/=P;} tot++; Sp W1; for(auto&v:B)W1.add(v); bool big=false; for(auto&v:B){W1.add(T(v));W1.add(J(v)); if(W1.dim()>x+2){big=true;break;}} if(big||W1.dim()<x+2)continue; reg++; Sp W; for(auto&v:B)W.add(v); int cs; bool mo=monoIn(W,&cs); int d=closure(W,W1); char s[99]; snprintf(s,99,"x=%d monomial=%d consecutive=%d closure %d of %d",x,mo,cs,d,x+2); cnt[s]++; } }
    printf("P=%d D=%d mode 2, dim W = %d, part %ld/%ld: %ld spaces, %ld with dim Q_1 = dim+2\n",P,D,x,part,np,tot,reg); for(auto&k:cnt)printf("   %s: %ld\n",k.first.c_str(),k.second); return 0; }
  if(mode==0){ for(int dg=1;dg<=D&&!stop;dg++){ long n=1; for(int i=1;i<dg;i++)n*=P; if(nr&&dg<D)continue; for(long z0=nr?0:part;z0<(nr?nr:n)&&!stop;z0+=nr?1:np){ long z=nr?(long)(g()%n):z0; V y(L,0); y[dg]=1; for(int i=1;i<dg;i++){y[i]=z%P;z/=P;} done++;
      for(int c=0;c<2;c++)for(int a=0;a<(c?P:2)&&!stop;a++){ Sp F; F.add(lc(T(y),-c,y)); F.add(lc(J(y),-a,y)); vector<Sp> Fs; if(F.dim()==2)Fs.push_back(F); else { for(int rep=0;rep<40;rep++){V v(L,0); for(int i=1;i<=D+1;i++)v[i]=g()%P; Sp G=F; if(G.add(v))Fs.push_back(G);} }
        for(auto&G:Fs){ if(G.has(y))continue; bool cst=isC(G,y,a,c); if(cst&&a)nimpl++; if(!cst&&MAXC<1)continue; E=G; path.clear(); path.push_back({a,c,cst?0:1,y}); Sp A,B=G; A.add(y);B.add(y); rec(A,B,cst?0:1);} } } } }
  else for(int d=1;d<=D&&!stop;d++){ long n=1; for(int i=1;i<=D+1;i++)n*=P; for(long z0=part;z0<n&&!stop;z0+=np){ long z=z0; V v(L,0); for(int i=1;i<=D+1;i++){v[i]=z%P;z/=P;} if(v[d]||v[d+1])continue; int l=0; for(int x:v)if(x){l=x;break;} if(l!=1)continue; done++; V m(L,0),m1(L,0); m[d]=1;m1[d+1]=1; Sp W,F; W.add(m);F.add(m);F.add(m1);F.add(v); E=F; path.clear(); rec(W,F,0);} }
  printf("P=%d D=%d mode=%d max b-stages=%d part %ld/%ld random=%ld: %ld starts%s; implicit new c-stages: %ld\n",P,D,mode,MAXC,part,np,nr,done,stop?" (STOPPED by the time limit, not complete)":"",nimpl); for(auto&k:cnt)printf("   %s: %ld\n",k.first.c_str(),k.second); }
