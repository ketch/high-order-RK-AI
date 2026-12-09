// Tails with b = 2 for DIRK methods, built backwards over F_P (test program, see NOTES.md).
// State: W = U_k(s), W1 = U_{k+1}(s), dim W1 = dim W + 2.  Going back over a new stage with diagonal entry a and node c
// adds one polynomial y to W and W1, with (t-c)y in W1, (J-a)y in W1, y not in W1.
// A stage is "free" (can have order >= k+2) if a = 0 and y is not in W1+tW1+JW1; otherwise it costs one b-stage.
// t must act diagonalizably on W/(last W) = W1/E.
// usage: tails3 P D LOWEST(1: type O, 0: type N) MAXCOST MODE [PART NPARTS]
//   environment: CLOSX=x0: closure test for all states of cost 0 with x >= x0; IMPL=0: only a = 0 in the closure
//   MODE 0: no down stage, W = 0 at the end, dim E = 2.   MODE 1: a down stage comes next, W = <t^d> or <t^d,t^(d+1)> at the end.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
#include <cstring>
using namespace std;
typedef array<int,14> Vec;             // coefficients of 1, t, ..., t^13
static int P,D,LOW,MAXC,MODE; static int N=14; static int inv[64];
static inline int md(long x){x%=P; if(x<0)x+=P; return (int)x;}
static Vec zero(){Vec v; v.fill(0); return v;}
static Vec Jop(const Vec&v){Vec r=zero(); for(int i=0;i+1<N;i++) if(v[i]) r[i+1]=md((long)v[i]*inv[(i+1)%P]); return r;}
static Vec Top(const Vec&v,int c){Vec r=zero(); for(int i=0;i<N;i++){ if(i+1<N) r[i+1]=md(r[i+1]+v[i]); r[i]=md(r[i]-(long)c*v[i]);} return r;}
static Vec axpy(const Vec&a,int m,const Vec&b){Vec r; for(int i=0;i<N;i++) r[i]=md(a[i]+(long)m*b[i]); return r;}
struct Sp{ vector<Vec> b; vector<int> pv;   // reduced echelon form, pivot = lowest index
  Vec red(Vec v)const{ for(size_t i=0;i<b.size();i++) if(v[pv[i]]) v=axpy(v,P-v[pv[i]],b[i]); return v;}
  bool add(Vec v){ v=red(v); int p=-1; for(int i=0;i<N;i++) if(v[i]){p=i;break;} if(p<0) return false; int q=inv[v[p]]; for(int i=0;i<N;i++) v[i]=md((long)v[i]*q);
    for(auto&w:b) if(w[p]) w=axpy(w,P-w[p],v); b.push_back(v); pv.push_back(p); return true;}
  bool has(const Vec&v)const{Vec r=red(v); for(int i=0;i<N;i++) if(r[i]) return false; return true;}
  int dim()const{return (int)b.size();} };
static int deg(const Vec&v){int d=-1; for(int i=0;i<N;i++) if(v[i]) d=i; return d;}
// kernel of the linear map given by images (list of vectors): combos sum x_i im_i = 0
static vector<vector<int>> kernel(const vector<Vec>&im){ int m=im.size(); vector<Vec> A=im; vector<vector<int>> T(m,vector<int>(m,0)); for(int i=0;i<m;i++)T[i][i]=1;
  vector<int> used(m,0); for(int c=0;c<N;c++){int p=-1; for(int i=0;i<m;i++) if(!used[i]&&A[i][c]){p=i;break;} if(p<0)continue; used[p]=1; int q=inv[A[p][c]];
    for(int i=0;i<m;i++) if(i!=p&&A[i][c]){int f=md(-(long)A[i][c]*q); A[i]=axpy(A[i],f,A[p]); for(int j=0;j<m;j++)T[i][j]=md(T[i][j]+(long)f*T[p][j]);}}
  vector<vector<int>> K; for(int i=0;i<m;i++) if(!used[i]) K.push_back(T[i]); return K;}
static bool monomialSpace(const Sp&W){ for(auto&v:W.b){int c=0; for(int i=0;i<N;i++) c+=(v[i]!=0); if(c>1) return false;} return true; }
struct Step{int a,c,cost; Vec y;};
static vector<Step> path; static map<array<int,2>,long> cnt; static map<array<int,2>,vector<Step>> ex; static map<array<int,2>,long> cntnm; static map<array<int,2>,vector<Step>> exnm;
static Sp Elast;
// is t diagonalizable on span(ys)+W0 modulo E?  ys: path; operator: y_i -> t y_i in W1 = E + W0' ... expressed modulo E (W0 in E)
static bool diag(){ int n=path.size(); vector<vector<int>> M(n,vector<int>(n,0)); // t y_i = sum M[i][j] y_j mod E
  vector<Vec> all; for(auto&s:path) all.push_back(s.y); for(auto&e:Elast.b) all.push_back(e);
  for(int i=0;i<n;i++){ vector<Vec> im=all; im.push_back(Top(path[i].y,0)); auto K=kernel(im); bool ok=false; for(auto&k:K) if(k[im.size()-1]){int q=md(-(long)inv[k[im.size()-1]]); for(int j=0;j<n;j++)M[i][j]=md((long)k[j]*q); ok=true;break;} if(!ok){fprintf(stderr,"internal\n");exit(1);} }
  // product over distinct nodes of (M-c) must be 0
  vector<int> cs; for(auto&s:path){bool f=false; for(int c:cs) f|=(c==s.c); if(!f) cs.push_back(s.c);} 
  vector<vector<int>> R(n,vector<int>(n,0)); for(int i=0;i<n;i++)R[i][i]=1;
  for(int c:cs){ vector<vector<int>> S(n,vector<int>(n,0)); for(int i=0;i<n;i++)for(int k=0;k<n;k++)if(R[i][k])for(int j=0;j<n;j++){int m=M[k][j]-(k==j?c:0); S[i][j]=md(S[i][j]+(long)R[i][k]*m);} R=S; }
  for(auto&r:R)for(int x:r) if(x) return false; return true; }
static long nodes=0;
// Closure test for exhausted states: functionals f on W1 (entries of later stages) with f(tw) = c f(w), f(Jw) = a f(w)+g(w),
// a^2 f(w)+g(Jw)+g(tw)-(c-a)g(w) = 0 for w in W, g in the span S of the functionals found before.  All of them are added to S until S is stable.
static int CLOSX=0, IMPL=1; static map<array<int,3>,long> clo;
static int closure(const Sp&W,const Sp&W1){ int n=W1.dim(), x=W.dim(); vector<vector<int>> S; // functionals as value vectors on W1.b
  auto co=[&](const Vec&v){ vector<int> r(n); for(int i=0;i<n;i++) r[i]=v[W1.pv[i]]; return r; }; // W1 is in reduced echelon form
  vector<vector<int>> cw,cJ,ct; for(auto&w:W.b){cw.push_back(co(w)); cJ.push_back(co(Jop(w))); ct.push_back(co(Top(w,0)));}
  for(;;){ int m=S.size(); Sp T; for(auto&f:S){Vec v=zero(); for(int i=0;i<n;i++)v[i]=f[i]; T.add(v);} 
    for(int a=0;a<(IMPL?P:1);a++)for(int c=0;c<P;c++){ // unknowns: f (n values), g = sum u_j S_j ; equations as rows -> columns of im
      vector<vector<int>> col(n+m,vector<int>(3*x,0));
      for(int l=0;l<x;l++){ for(int i=0;i<n;i++){ col[i][l]=md(ct[l][i]-(long)c*cw[l][i]); col[i][x+l]=md(cJ[l][i]-(long)a*cw[l][i]); col[i][2*x+l]=md((long)a*a%P*cw[l][i]); }
        for(int j=0;j<m;j++){ long gw=0,gJ=0,gt=0; for(int i=0;i<n;i++){gw+=(long)S[j][i]*cw[l][i];gJ+=(long)S[j][i]*cJ[l][i];gt+=(long)S[j][i]*ct[l][i];} col[n+j][x+l]=md(-gw); col[n+j][2*x+l]=md(gJ%P+gt%P-(long)md(c-a)*(gw%P)); } }
      // kernel by elimination on combinations
      int M=n+m,R=3*x; vector<vector<int>> A=col,I(M,vector<int>(M,0)); for(int i=0;i<M;i++)I[i][i]=1; vector<int> us(M,0);
      for(int q=0;q<R;q++){int p=-1; for(int i=M-1;i>=0;i--) if(!us[i]&&A[i][q]){p=i;break;} if(p<0)continue; us[p]=1; int iv=inv[A[p][q]]; for(int i=0;i<M;i++) if(i!=p&&A[i][q]){int f=md(-(long)A[i][q]*iv); for(int z=0;z<R;z++)A[i][z]=md(A[i][z]+(long)f*A[p][z]); for(int z=0;z<M;z++)I[i][z]=md(I[i][z]+(long)f*I[p][z]);}}
      for(int i=0;i<M;i++) if(!us[i]){Vec v=zero(); for(int z=0;z<n;z++)v[z]=I[i][z]; T.add(v);} }
    if(T.dim()==m) return m; S.clear(); for(auto&v:T.b) S.push_back(vector<int>(v.begin(),v.begin()+n)); } }
static void rec(const Sp&W,const Sp&W1,int cost,int base){
  nodes++; int x=W.dim(); array<int,2> key={cost,x}; cnt[key]++; if(!ex.count(key)) ex[key]=path;
  { bool mono=false; for(int i=0;i<N;i++){Vec m=zero(); m[i]=1; if(W.has(m)) mono=true;} if(!mono){cntnm[key]++; if(!exnm.count(key)) exnm[key]=path;} }
  if(CLOSX&&cost==0&&x>=CLOSX){ int d=closure(W,W1); bool mono=false; for(int i=0;i<N;i++){Vec m=zero(); m[i]=1; if(W.has(m)) mono=true;} clo[{x,d,mono}]++; if(d==x+2&&clo[{x,d,mono}]<=3){printf("full closure x=%d mono=%d:",x,mono); for(auto&v:W.b){printf(" ["); for(int i=0;i<=D+1;i++)printf("%d%s",v[i],i<=D?",":"]");} printf(" in W1:"); for(auto&v:W1.b){printf(" ["); for(int i=0;i<=D+1;i++)printf("%d%s",v[i],i<=D?",":"]");} printf("\n");} }
  if(x>=10) return;
  Sp Q=W1; for(auto&v:W1.b){Q.add(Top(v,0)); Q.add(Jop(v));}
  for(int c=0;c<P;c++){
    // elements e of W1 divisible by (t-c) with quotient of lowest order >= LOW
    vector<Vec> im; for(auto&v:W1.b){ Vec r=zero(); long s=0,p=1; for(int i=0;i<N;i++){s+=p*v[i]; s%=P; p=p*c%P;} r[0]=md(s); if(c==0&&LOW==1) r[1]=v[1]; im.push_back(r);} 
    auto K=kernel(im); if(K.empty()) continue; vector<Vec> ys;
    for(auto&k:K){ Vec e=zero(); for(size_t i=0;i<k.size();i++) e=axpy(e,k[i],W1.b[i]); Vec y=zero(); // divide by (t-c): from the top
      int r=0; for(int i=N-1;i>=1;i--){ r=md(e[i]+(long)c*r); y[i-1]=r; } ys.push_back(y);} 
    for(int a=0;a<P;a++){ if(a&&cost>=MAXC) break;
      vector<Vec> im2; for(auto&y:ys) im2.push_back(W1.red(axpy(Jop(y),P-a,y))); auto K2=kernel(im2); if(K2.empty()) continue;
      Sp S=W; vector<Vec> nb; for(auto&k:K2){Vec y=zero(); for(size_t i=0;i<k.size();i++) y=axpy(y,k[i],ys[i]); Vec r=W.red(y); if(S.add(y)) nb.push_back(r);} 
      int m=nb.size(); if(!m) continue; long tot=1; for(int i=0;i<m;i++) tot*=P;
      for(long z=1;z<tot;z++){ long q=z; int lead=0; Vec y=zero(); for(int i=0;i<m;i++){int d=q%P;q/=P; if(d&&!lead)lead=d; if(d)y=axpy(y,d,nb[i]);} if(lead!=1) continue;
        if(W1.has(y)) continue; if(deg(y)>D) continue; int cst=(a==0&&!Q.has(y))?0:1; if(cost+cst>MAXC) continue;
        path.push_back({a,c,cst,y}); if(diag()){ Sp A=W,B=W1; A.add(y); B.add(y); rec(A,B,cost+cst,base);} path.pop_back(); }
    } } }
int main(int argc,char**argv){ P=atoi(argv[1]);D=atoi(argv[2]);LOW=atoi(argv[3]);MAXC=atoi(argv[4]);MODE=atoi(argv[5]); int part=argc>7?atoi(argv[6]):0,np=argc>7?atoi(argv[7]):1;
  if(P<=D+4||P>61||D+4>N){printf("P or D out of range\n");return 1;} for(int i=1;i<P;i++)for(int j=1;j<P;j++) if(i*j%P==1) inv[i]=j;
  if(getenv("CLOSX")) CLOSX=atoi(getenv("CLOSX")); if(getenv("IMPL")) IMPL=atoi(getenv("IMPL"));
  // D: largest degree of the elements of W
  if(MODE==0){ // last stage: y monic of degree <= D, (a,c) up to scaling of t
    long tot=1; for(int i=LOW;i<D;i++) tot*=P; 
    for(int dg=LOW;dg<=D;dg++){ long n=1; for(int i=LOW;i<dg;i++) n*=P; for(long z=part;z<n;z+=np){ long q=z; Vec y=zero(); y[dg]=1; for(int i=LOW;i<dg;i++){y[i]=q%P;q/=P;}
      for(int c=0;c<P;c++)for(int a=0;a<P;a++){ if(a&&MAXC==0)break; if(c>1) continue; if(c==0&&a>1) continue;
        Vec e1=Top(y,c),e2=axpy(Jop(y),P-a,y); Sp E; E.add(e1);E.add(e2); vector<Sp> Es; if(E.dim()==2) Es.push_back(E); else if(D<=5){ // one more free element, degree <= D+1
            long m=1; for(int i=LOW;i<=D+1;i++) m*=P; for(long u=1;u<m;u++){long w=u; Vec v=zero(); for(int i=LOW;i<=D+1;i++){v[i]=w%P;w/=P;} Vec r=E.red(v); if(r!=v) continue; int l=0; for(int i=0;i<N;i++) if(v[i]){l=v[i];break;} if(l!=1) continue; Sp F=E; F.add(v); Es.push_back(F);} }
        for(auto&F:Es){ if(F.has(y)) continue; Sp Q=F; for(auto&v:F.b){Q.add(Top(v,0));Q.add(Jop(v));} int cst=(a==0&&!Q.has(y))?0:1; if(cst>MAXC) continue;
          Elast=F; path.clear(); path.push_back({a,c,cst,y}); Sp A,B=F; A.add(y);B.add(y); rec(A,B,cst,0);} } } } }
  else { // W0 = <t^d> (MODE 1) or <t^d,t^(d+1)> (MODE 2), E = t^d P_{m+1} + <v>
    int m0=MODE-1; for(int d=LOW;d+m0+1<=D+1;d++){ long m=1; for(int i=LOW;i<=D+1;i++) m*=P; for(long u=1+part;u<m;u+=np){ long w=u; Vec v=zero(); for(int i=LOW;i<=D+1;i++){v[i]=w%P;w/=P;} Sp W0,E; for(int i=0;i<=m0;i++){Vec e=zero();e[d+i]=1;W0.add(e);E.add(e);} {Vec e=zero();e[d+m0+1]=1;E.add(e);} Vec r=E.red(v); if(r!=v) continue; int l=0; for(int i=0;i<N;i++) if(v[i]){l=v[i];break;} if(l!=1) continue; E.add(v); Elast=E; path.clear(); rec(W0,E,0,0);} } }
  printf("P=%d D=%d lowest=%d maxcost=%d mode=%d part %d/%d: %ld states\n",P,D,LOW,MAXC,MODE,part,np,nodes);
  for(auto&kv:clo) printf(" closure (cost 0): x=%d, dimension %d of %d, monomial in W %d: %ld states\n",kv.first[0],kv.first[1],kv.first[0]+2,kv.first[2],kv.second);
  for(auto&kv:cnt){ auto&k=kv.first; printf(" cost %d x=%d: %ld (without monomials %ld)",k[0],k[1],kv.second,cntnm.count(k)?cntnm[k]:0L); if(1){ printf("  e.g. (a,c,cost) from the last stage back:"); for(auto&s:(exnm.count(k)?exnm[k]:ex[k])){printf(" (%d,%d,%d;",s.a,s.c,s.cost); for(int i=0;i<=D;i++)printf("%s%d",i?",":" ",s.y[i]); printf(")");}} printf("\n"); }
}
