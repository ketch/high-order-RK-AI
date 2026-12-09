// Lemmas 3 and 4 of dirk/lower3: spaces of polynomials that are still to be killed, b = 2, no a-stage left.
// usage: spaces P D PART [DROP]
//   polynomials c_1 t + ... modulo P; W in T_D (degree <= D, zero at 0), W1 in T_(D+1).  P > D+3.
//   PART 0: no down stage while W != 0.   PART 1: a down stage leaves W = <t^d>.   PART 2: ... leaves W = <t^d,t^(d+1)>
//   DROP 0: all conditions.  1: the columns need not satisfy A^2y-DAy+ADy = 0 in exhausted states (control).
//   DROP 2: no condition on exhausted states at all (control).
//   DROP 3: all conditions and (Ext): the functional of a new c-stage, which is in V_(k+2), extends to Q_1(W1): f(Jw) = 0, f(tw) = c f(w) for w in W1,
//           that is, y is not in W1(after)+JW1+(t-c)W1.  (Not used in the proof of Lemma 4.)
// States are built backwards.  E = U_(k+1) at the end of the part (dim 2, or 3, 4 with the monomials left by the down stage).
// t is diagonalizable on W/Wend = W1/E, so every new stage (diagonal entry a, node c) gives y with
//   (t-c)y in E,  (J-a)y in W1(after the stage),  y not in W1(after).  New c-stages have a = 0 (Lemma 1); a != 0 needs a b-stage.
// An exhausted state (both b-stages used) must pass "closure": the entries f_i at later stages (a = a_ii, c = c_i, g = sum_(j<i) a_ij f_j)
//   f_i(tw) = c f_i(w),  f_i(Jw) = a f_i(w)+g(w),  a^2 f_i(w)+a g(w)+g(Jw)+g(tw) = c g(w)  for w in W
//   must span the dual of W1.  More functionals only allow more g, so the largest span is found by adding all solutions.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
using namespace std;
typedef long long ll;
int P,D,N,PART,DROP; int inv_[64];
const int M=12;
struct V{ int a[M]; };                      // a[i]: coefficient of t^(i+1)
static inline V zero(){V v; memset(&v,0,sizeof v); return v;}
static inline bool isz(const V&v){for(int i=0;i<N;i++) if(v.a[i]) return false; return true;}
V mulJ(const V&y){V r=zero(); for(int i=0;i+1<N;i++) r.a[i+1]=y.a[i]*inv_[(i+2)%P]%P; return r;}
V mulT(const V&y,int c){V r=zero(); for(int i=0;i<N;i++){ if(i>0) r.a[i]=y.a[i-1]; r.a[i]=((r.a[i]-c*y.a[i])%P+P)%P;} return r;}
struct Sp{ int n=0; V r[8]; int p[8];
  V red(V v)const{ for(int k=0;k<n;k++){int c=v.a[p[k]]; if(c) for(int i=0;i<N;i++) v.a[i]=((v.a[i]-c*r[k].a[i])%P+P)%P;} return v;}
  bool add(const V&v0){ V v=red(v0); int q=0; while(q<N&&!v.a[q]) q++; if(q==N) return false; int c=inv_[v.a[q]];
    for(int i=0;i<N;i++) v.a[i]=v.a[i]*c%P;
    for(int k=0;k<n;k++){int d=r[k].a[q]; if(d) for(int i=0;i<N;i++) r[k].a[i]=((r[k].a[i]-d*v.a[i])%P+P)%P;}
    if(n>=8){printf("overflow\n"); exit(1);} r[n]=v; p[n]=q; n++; return true;}
  bool has(const V&v)const{return isz(red(v));}
  // coordinates of v in the basis r
  bool coord(const V&v,int*x)const{ V w=v; for(int k=0;k<n;k++){x[k]=v.a[p[k]];} return has(v);} };
struct Y{V y; int a,c;};
// all lines y (up to scaling) with (t-c)y in E, (J-a)y in W1, y not in W1
void cands(const Sp&E,const Sp&W1,vector<Y>&out){
  for(int c=0;c<P;c++){ V b[8]; int m=0; int val[8]; int piv=-1;
    for(int k=0;k<E.n;k++){ ll s=0; if(c==0) s=E.r[k].a[0]; else {ll pw=1; for(int i=0;i<N;i++){pw=pw*c%P; s+=pw*E.r[k].a[i];}} val[k]=s%P; if(val[k]) piv=k; }
    for(int k=0;k<E.n;k++){ if(k==piv) continue; V e=E.r[k]; if(val[k]){int q=val[k]*inv_[val[piv]]%P; for(int i=0;i<N;i++) e.a[i]=((e.a[i]-q*E.r[piv].a[i])%P+P)%P;}
      // divide by t-c, from the top
      V y=zero(); int car=0; for(int i=N-1;i>=1;i--){ car=(e.a[i]+c*car)%P; y.a[i-1]=car; } b[m++]=y; }
    if(!m) continue; V rJ[8],ry[8]; for(int i=0;i<m;i++){rJ[i]=W1.red(mulJ(b[i])); ry[i]=W1.red(b[i]);}
    int tot=1; for(int i=0;i<m;i++) tot*=P;
    for(int code=1;code<tot;code++){ int co[8],z=code,f=0; for(int i=0;i<m;i++){co[i]=z%P; z/=P; if(!f&&co[i]) f=co[i];} if(f!=1) continue;
      V a1=zero(),a2=zero(),y=zero(); for(int i=0;i<N;i++){ int s1=0,s2=0,s3=0; for(int j=0;j<m;j++){s1+=co[j]*rJ[j].a[i]; s2+=co[j]*ry[j].a[i]; s3+=co[j]*b[j].a[i];} a1.a[i]=s1%P;a2.a[i]=s2%P;y.a[i]=s3%P;}
      int q=0; while(q<N&&!a2.a[q]) q++; if(q==N) continue; int a=a1.a[q]*inv_[a2.a[q]]%P; bool ok=true; for(int i=0;i<N;i++) if((a1.a[i]-a*a2.a[i])%P){ok=false;break;}
      if(ok) out.push_back({y,a,c}); } } }
// linear algebra for the closure
int kern(vector<vector<int>>&m,int nc,vector<vector<int>>&ker){ int r=0; vector<int> pc; int nr=m.size();
  for(int c=0;c<nc&&r<nr;c++){int p=-1; for(int i=r;i<nr;i++) if(m[i][c]){p=i;break;} if(p<0) continue; swap(m[p],m[r]); int iv=inv_[m[r][c]]; for(int j=0;j<nc;j++) m[r][j]=m[r][j]*iv%P;
    for(int i=0;i<nr;i++) if(i!=r&&m[i][c]){int q=m[i][c]; for(int j=0;j<nc;j++) m[i][j]=((m[i][j]-q*m[r][j])%P+P)%P;} pc.push_back(c); r++;}
  ker.clear(); vector<char> is(nc,0); for(int c:pc) is[c]=1; for(int f=0;f<nc;f++) if(!is[f]){vector<int> v(nc,0); v[f]=1; for(int i=0;i<r;i++) v[pc[i]]=(P-m[i][f])%P; ker.push_back(v);} return r;}
int closure(const Sp&W,const Sp&W1){ int n=W1.n,x=W.n; vector<vector<int>> w(x,vector<int>(n)),tw=w,jw=w; int t[8];
  for(int i=0;i<x;i++){ if(!W1.coord(W.r[i],t)){printf("W not in W1\n");exit(1);} for(int j=0;j<n;j++) w[i][j]=t[j];
    if(!W1.coord(mulT(W.r[i],0),t)){printf("tW not in W1\n");exit(1);} for(int j=0;j<n;j++) tw[i][j]=t[j];
    if(!W1.coord(mulJ(W.r[i]),t)){printf("JW not in W1\n");exit(1);} for(int j=0;j<n;j++) jw[i][j]=t[j]; }
  vector<vector<int>> S; // echelon
  auto addS=[&](vector<int> v){ for(auto&s:S){int q=0; while(!s[q]) q++; int c=v[q]; if(c) for(int j=0;j<n;j++) v[j]=((v[j]-c*s[j])%P+P)%P;} int q=0; while(q<n&&!v[q]) q++; if(q==n) return false; int iv=inv_[v[q]]; for(int j=0;j<n;j++) v[j]=v[j]*iv%P; for(auto&s:S){int c=s[q]; if(c) for(int j=0;j<n;j++) s[j]=((s[j]-c*v[j])%P+P)%P;} S.push_back(v); return true;};
  bool ch=true; while(ch&&(int)S.size()<n){ ch=false; for(int a=0;a<P&&!ch;a++) for(int c=0;c<P&&!ch;c++){ int ns=S.size(),nc=n+ns; vector<vector<int>> m;
      for(int i=0;i<x;i++){ vector<int> e1(nc,0),e2(nc,0),e3(nc,0); for(int j=0;j<n;j++){ e1[j]=((tw[i][j]-c*w[i][j])%P+P)%P; e2[j]=((jw[i][j]-a*w[i][j])%P+P)%P; e3[j]=a*a%P*w[i][j]%P; }
        for(int l=0;l<ns;l++){ int gw=0,gj=0,gt=0; for(int j=0;j<n;j++){gw+=S[l][j]*w[i][j]; gj+=S[l][j]*jw[i][j]; gt+=S[l][j]*tw[i][j];} e2[n+l]=((-gw)%P+P)%P; e3[n+l]=(((a-c)*(gw%P)+gj+gt)%P+P)%P; }
        m.push_back(e1); m.push_back(e2); if(DROP!=1) m.push_back(e3); }
      vector<vector<int>> K; kern(m,nc,K); for(auto&v:K){ vector<int> f(v.begin(),v.begin()+n); if(addS(f)) ch=true; } } }
  return S.size(); }
// Lemma 3 (iii) for a space W with x = 3: returns "" if it holds, else a message.
// solutions f (and g in <S>) for given S, a, c as in closure; G: S as list
void sols(const vector<vector<int>>&w,const vector<vector<int>>&tw,const vector<vector<int>>&jw,const vector<vector<int>>&S,int n,int a,int c,vector<vector<int>>&K){
  int ns=S.size(),nc=n+ns,x=w.size(); vector<vector<int>> m; for(int i=0;i<x;i++){ vector<int> e1(nc,0),e2(nc,0),e3(nc,0); for(int j=0;j<n;j++){ e1[j]=((tw[i][j]-c*w[i][j])%P+P)%P; e2[j]=((jw[i][j]-a*w[i][j])%P+P)%P; e3[j]=a*a%P*w[i][j]%P; }
    for(int l=0;l<ns;l++){ int gw=0,gj=0,gt=0; for(int j=0;j<n;j++){gw+=S[l][j]*w[i][j]; gj+=S[l][j]*jw[i][j]; gt+=S[l][j]*tw[i][j];} e2[n+l]=((-gw)%P+P)%P; e3[n+l]=(((a-c)*(gw%P)+gj+gt)%P+P)%P; } m.push_back(e1); m.push_back(e2); m.push_back(e3);} kern(m,nc,K); }
int rank_(vector<vector<int>> m,int nc){ vector<vector<int>> k; return kern(m,nc,k);}
string struct3(const Sp&W,const Sp&W1){ int n=W1.n,x=W.n; vector<vector<int>> w(x,vector<int>(n)),tw=w,jw=w; int t[8];
  for(int i=0;i<x;i++){ W1.coord(W.r[i],t); for(int j=0;j<n;j++) w[i][j]=t[j]; W1.coord(mulT(W.r[i],0),t); for(int j=0;j<n;j++) tw[i][j]=t[j]; W1.coord(mulJ(W.r[i]),t); for(int j=0;j<n;j++) jw[i][j]=t[j]; }
  auto onW=[&](const vector<int>&f){vector<int> r(x); for(int i=0;i<x;i++){int s=0; for(int j=0;j<n;j++) s+=f[j]*w[i][j]; r[i]=s%P;} return r;};
  vector<vector<int>> K,none; sols(w,tw,jw,none,n,0,0,K); if(K.size()!=1) return "dim Phi_0 != 1"; auto f0=K[0]; int X=0; vector<int> fX;
  for(int c=1;c<P;c++){ sols(w,tw,jw,none,n,0,c,K); if(K.size()){ if(X||K.size()>1) return "Phi_X"; X=c; fX=K[0]; } } if(!X) return "no X";
  vector<vector<int>> m; for(int i=0;i<x;i++){ vector<int> e1(n+1,0),e2(n+1,0); for(int j=0;j<n;j++){e1[j]=((tw[i][j]-X*w[i][j])%P+P)%P; e2[j]=jw[i][j];} e2[n]=(P-onW(fX)[i])%P; m.push_back(e1); m.push_back(e2);} kern(m,n+1,K);
  vector<int> psi; for(auto&v:K) if(v[n]){psi=v; psi.resize(n);} if(psi.empty()) return "no psi";
  if(rank_({onW(f0),onW(fX),onW(psi)},x)<3) return "dependent on W";
  // as long as W is not killed, all later entries are in L, explicit if they are new, node 0 or X
  vector<vector<vector<int>>> SS={{},{f0},{fX},{f0,fX},{fX,psi}}; for(auto&S:SS) for(int a=0;a<P;a++) for(int c=0;c<P;c++){ sols(w,tw,jw,S,n,a,c,K); for(auto&v:K){ vector<int> f(v.begin(),v.begin()+n);
      vector<vector<int>> L={f0,fX,psi,f}; if(rank_(L,n)>3) return "entry outside L"; auto S1=S; S1.push_back(f); if(rank_(S1,n)>(int)S.size()&&(a||(c&&c!=X))) return "other node"; } }
  return ""; }
struct St{Sp W,W1; string h;};
map<string,ll> cnt; map<string,string> ex; map<pair<int,string>,ll> x3;
string show(const Sp&W){string s; for(int k=0;k<W.n;k++){s+="["; for(int i=0;i<N-1;i++) s+=to_string(W.r[k].a[i])+(i<N-2?" ":""); s+="]";} return s;}
bool mono(const Sp&W){ for(int i=0;i<N-1;i++){V v=zero(); v.a[i]=1; if(W.has(v)) return true;} return false;}
bool monopair(const Sp&W){ for(int i=0;i<N-2;i++){V v=zero(),u=v; v.a[i]=1; u.a[i+1]=1; if(W.has(v)&&W.has(u)) return true;} return false;}
void rec(const string&key,const St&s){ if(!cnt[key]++) ex[key]=s.h+" W="+show(s.W); }
int best[3]={0,0,0}; string bex[3];
map<string,int> seenc;   // cache of closures
bool exok(const St&s){ if(DROP==2) return true; if(s.W.n<=1) return true;
  auto canon=[&](const Sp&S){vector<pair<int,int>> o; for(int k=0;k<S.n;k++) o.push_back({S.p[k],k}); sort(o.begin(),o.end()); string r; for(auto&q:o) for(int i=0;i<N;i++) r+=char('a'+S.r[q.second].a[i]); return r;};
  string k=canon(s.W)+"|"+canon(s.W1); auto it=seenc.find(k); if(it!=seenc.end()) return it->second;
  bool ok= closure(s.W,s.W1)==s.W1.n; if(seenc.size()<3000000) seenc[k]=ok; 
  if(s.W.n>=2){ string q="exhausted x="+to_string(s.W.n)+(ok?" possible":" impossible")+(mono(s.W)?(monopair(s.W)?" pair":" monomial"):" nomonomial"); if(ok||s.W.n>2) rec(q,s); if(ok&&s.W.n==3){ string e=struct3(s.W,s.W1); rec("  Lemma 3 (iii) for x=3: "+(e==""?string("holds"):"FAILS "+e),s);} } return ok; }
void note(int b,const St&s){ if(s.W.n>best[b]){best[b]=s.W.n; bex[b]=s.h+" W="+show(s.W);} cnt["used b="+to_string(b)+" x="+to_string(s.W.n)]++; }
St ext(const St&s,const Y&q,bool b){ St n=s; n.W.add(q.y); n.W1.add(q.y); n.h+=string(b?" b":" c")+"("+to_string(q.a)+","+to_string(q.c)+")"; return n;}
// phase: number of b-stages after the present state that are used up.  exh: no b-stage remains before... (state must be exhausted)
bool extends(const Sp&W1,const Sp&after,const Y&q){ // in one more degree
  N++; Sp B; for(int k=0;k<after.n;k++) B.add(after.r[k]); struct Big{vector<V> r; vector<int> p;} b; auto red=[&](V v){ for(size_t k=0;k<b.r.size();k++){int c=v.a[b.p[k]]; if(c) for(int i=0;i<N;i++) v.a[i]=((v.a[i]-c*b.r[k].a[i])%P+P)%P;} return v;};
  auto add=[&](V v){ v=red(v); int z=0; while(z<N&&!v.a[z]) z++; if(z==N) return; int c=inv_[v.a[z]]; for(int i=0;i<N;i++) v.a[i]=v.a[i]*c%P; b.r.push_back(v); b.p.push_back(z); };
  for(int k=0;k<after.n;k++) add(after.r[k]); for(int k=0;k<W1.n;k++){ add(mulJ(W1.r[k])); add(mulT(W1.r[k],q.c)); } bool ok=!isz(red(q.y)); N--; return ok; }
map<string,char> vis;   // states seen for the present E
string canonW(const Sp&S){vector<pair<int,int>> o; for(int k=0;k<S.n;k++) o.push_back({S.p[k],k}); sort(o.begin(),o.end()); string r; for(auto&q:o) for(int i=0;i<N;i++) r+=char('a'+S.r[q.second].a[i]); return r;}
void dfs(const Sp&E,const St&s,int nb,bool exh){ // s is a valid state with nb b-stages used after it
  { char&v=vis[canonW(s.W)+char('0'+nb)+char('0'+exh)]; if(v) return; v=1; }
  note(nb,s); vector<Y> c; cands(E,s.W1,c);
  for(auto&q:c){ if(q.a==0){ St n=ext(s,q,false); bool xt= DROP!=3||extends(n.W1,s.W1,q); if(exh){ if(xt&&exok(n)) dfs(E,n,nb,true); if(nb==0){ // an explicit new or idle b-stage ends the exhausted part
                     dfs(E,n,1,false);} }
                   else if(xt) dfs(E,n,nb,false); else if(nb<2) dfs(E,n,nb+1,false); }
    else { if(nb==0) dfs(E,ext(s,q,true),1,false); else if(nb==1) dfs(E,ext(s,q,true),2,false); } } }
// with exh and nb==0, "dfs(...,1,false)" uses the b-stage as an explicit new stage; the same for the second one is covered because
// explicit new stages are allowed freely in non exhausted states.
ll starts=0;
void start(const Sp&E,const Sp&Wend,const string&h,int nb){ starts++; vis.clear(); St s; s.W=Wend; s.W1=E; s.h=h; dfs(E,s,nb,nb==0); }
int main(int c_,char**v_){ P=atoi(v_[1]); D=atoi(v_[2]); PART=atoi(v_[3]); DROP=c_>4?atoi(v_[4]):0; N=D+1; if(N+1>M||P<=D+3) return 1; for(int i=1;i<P;i++) for(int j=1;j<P;j++) if(i*j%P==1) inv_[i]=j;
  setvbuf(stdout,0,_IOLBF,0);
  if(PART==0){ // last new stage: y1 with entries (a1,c1); scaling t -> la t: (a1,c1) in {(0,0),(0,1),(1,*)}
    vector<pair<int,int>> ac={{0,0},{0,1}}; for(int c=0;c<P;c++) ac.push_back({1,c});
    ll tot=1; for(int i=0;i<D;i++) tot*=P;
    for(ll code=1;code<tot;code++){ V y=zero(); ll z=code; int f=0; for(int i=0;i<D;i++){y.a[i]=z%P; z/=P; if(!f) f=y.a[i];} if(f!=1) continue;
      for(auto&q:ac){ Sp E; V e1=mulT(y,q.second),e2=mulJ(y); for(int i=0;i<N;i++) e2.a[i]=((e2.a[i]-q.first*y.a[i])%P+P)%P; E.add(e1); E.add(e2);
        vector<Sp> Es; if(E.n==2) Es.push_back(E); else { // y a monomial: second generator free
          ll t2=1; for(int i=0;i<N;i++) t2*=P; for(ll cc=1;cc<t2;cc++){ V e=zero(); ll zz=cc; int g=0; for(int i=0;i<N;i++){e.a[i]=zz%P; zz/=P; if(!g) g=e.a[i];} if(g!=1||e.a[E.p[0]]) continue; Sp F=E; F.add(e); if(F.n==2&&!F.has(y)){ // dfs finds y itself
              Sp Z; start(F,Z,"",0);} } continue; }
        for(auto&F:Es) if(!F.has(y)){ Sp Z; start(F,Z,"",0);} } } }
  else { int m=PART; // Wend = <t^d..t^(d+m-1)>, E = <t^d..t^(d+m), e>
    for(int d=1;d+m<=N;d++){ Sp B,W; for(int i=0;i<=m;i++){V e=zero(); e.a[d-1+i]=1; B.add(e); if(i<m) W.add(e);} ll tot=1; for(int i=0;i<N-m-1;i++) tot*=P;
      for(ll code=1;code<tot;code++){ V e=zero(); ll z=code; int f=0; for(int i=0;i<N;i++){ if(i>=d-1&&i<=d-1+m) continue; e.a[i]=z%P; z/=P; if(!f) f=e.a[i];} if(f!=1) continue; Sp E=B; E.add(e);
        start(E,W,"down d="+to_string(d),m-1); } } }
  printf("P=%d D=%d PART=%d DROP=%d: %lld spaces E\n",P,D,PART,DROP,starts);
  for(int b=0;b<3;b++) if(best[b]) printf("  at most %d b-stage(s) used: largest x = %d   example (last stage first; (a,c)):%s\n",b,best[b],bex[b].c_str());
  for(auto&q:cnt) printf("  %-45s %lld\n",q.first.c_str(),q.second);
  for(auto&q:ex) printf("  ex. %s: %s\n",q.first.c_str(),q.second.c_str()); }
