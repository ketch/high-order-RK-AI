// Exhaustive test over F_P of the row arguments in NOTES.md, Section 4 (written from the equations, not from the hand solution).
// A chain is a list of rows r, one ending at each of consecutive stages.  Row r has a level v (it is orthogonal to F_v),
// moments nu_j(r) = r D^j z / j!  (J0 <= j <= v; J0 = 1 for type O, 0 for type N), and
//   rA = kappa r + sum al_l r_l,  rD = lam r + sum be_l r_l   (earlier rows l of level >= v-1),
//   nu_{j+1}(r) = nu_j(rA),  (j+1) nu_{j+1}(r) = nu_j(rD)     (J0 <= j <= v-1).
// D diagonal: if lam equals the lam of the preceding stage, the coefficient of the preceding row in rD is 0.
// Excluded: rows that, up to adding earlier rows of level >= v, satisfy rA = kappa r and rD = lam r (Lemma 4).
// Zero rule (Lemma 8): where the dimension grows by one, the first row has no three consecutive zero moments.
// Build: mkdir -p tmp; c++ -O2 -std=c++17 -o tmp/chains chains.cpp.  Run: tmp/chains P (exclusions; prime P >= 11), tmp/chains P 20 (openings)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <map>
#include <cassert>
using namespace std; typedef vector<int> V;
int P; int inv_[200]; int J0;
int md(long a){a%=P; return a<0?a+P:a;}
struct Row{int v; V m; int ka,la; V al,be;};        // al,be indexed by earlier rows
typedef vector<Row> Ch;
vector<V> null_space(vector<V> M,int n){ vector<int> piv; int r=0;
  for(int c=0;c<n&&r<(int)M.size();c++){int i=r;while(i<(int)M.size()&&!M[i][c])i++; if(i==(int)M.size())continue; swap(M[i],M[r]);
    int iv=inv_[M[r][c]]; for(int k=c;k<n;k++)M[r][k]=M[r][k]*iv%P;
    for(int t=0;t<(int)M.size();t++)if(t!=r&&M[t][c]){int f=M[t][c];for(int k=c;k<n;k++)M[t][k]=md(M[t][k]-(long)f*M[r][k]);} piv.push_back(c);r++;}
  vector<V> B; vector<char> isp(n,0); for(int c:piv)isp[c]=1;
  for(int f=0;f<n;f++)if(!isp[f]){V x(n,0);x[f]=1;for(int i=0;i<r;i++)x[piv[i]]=md(-M[i][f]);B.push_back(x);} return B;}
struct Ech{ map<int,V> b; bool add(V x){ for(size_t j=0;j<x.size();j++) if(x[j]){ auto it=b.find(j); if(it==b.end()){int iv=inv_[x[j]];for(auto&t:x)t=t*iv%P;b[j]=x;return true;}
      int f=x[j]; for(size_t k=0;k<x.size();k++)x[k]=md(x[k]-(long)f*it->second[k]); } return false;} };
bool zero3(const V&m,int K){int run=0; for(int j=J0;j<=K;j++){ if(m[j])run=0; else if(++run==3)return true;} return false;}
template<class F> void proj(int q,F f){ V c(q,0); for(int lead=0;lead<q;lead++){ long tot=1;for(int i=lead+1;i<q;i++)tot*=P; for(long t=0;t<tot;t++){ for(auto&x:c)x=0; c[lead]=1; long u=t; for(int i=lead+1;i<q;i++){c[i]=u%P;u/=P;} f(c);} } }
template<class F> void extend(const Ch&ch,int v,F f){
  int L=ch.size(); vector<int> use; for(int l=0;l<L;l++) if(ch[l].v>=v-1) use.push_back(l);
  int u=use.size(), n=(v+1)+2*u;                       // w_0..w_v, al, be  (w_0 forced 0 if J0=1)
  for(int ka=0;ka<P;ka++)for(int la=0;la<P;la++){
    vector<V> M;
    for(int j=J0;j<=v-1;j++){ V a(n,0),b(n,0); a[j+1]=1;a[j]=md(-ka); b[j+1]=md(j+1);b[j]=md(-la); for(int i=0;i<u;i++){a[v+1+i]=md(-ch[use[i]].m[j]); b[v+1+u+i]=md(-ch[use[i]].m[j]);} M.push_back(a);M.push_back(b);}
    if(J0==1){V a(n,0);a[0]=1;M.push_back(a);}
    if(u&&use[u-1]==L-1&&ch[L-1].la==la){V a(n,0);a[v+1+2*u-1]=1;M.push_back(a);}
    auto B=null_space(M,n);
    Ech T,S; // T: trivial solutions (earlier rows of level >= v); S: solutions whose al,be agree with a trivial one
    vector<V> triv;
    for(int i=0;i<u;i++){const Row&r=ch[use[i]]; if(r.v<v)continue; V x(n,0); for(int j=J0;j<=v;j++)x[j]=r.m[j]; bool ok=true;
      for(int k=0;k<L;k++){int a=k<(int)r.al.size()?r.al[k]:0,b=k<(int)r.be.size()?r.be[k]:0; if(k==use[i]){a=md(r.ka-ka);b=md(r.la-la);} if(!a&&!b)continue; int pos=-1;for(int t=0;t<u;t++)if(use[t]==k)pos=t; if(pos<0){ok=false;break;} x[v+1+pos]=a;x[v+1+u+pos]=b;}
      assert(ok); triv.push_back(x); T.add(x);}
    vector<V> C; for(auto&x:B) if(T.add(x)) C.push_back(x);        // complement of the trivial solutions
    if(C.empty())continue;
    Ech AB; for(auto&t:triv){AB.add(V(t.begin()+v+1,t.end()));}
    assert(C.size()<=5);
    proj(C.size(),[&](const V&c){ V x(n,0); for(size_t i=0;i<C.size();i++)for(int k=0;k<n;k++)x[k]=(x[k]+c[i]*C[i][k])%P;
      Ech A2=AB; if(!A2.add(V(x.begin()+v+1,x.end())))return;      // eigenrow, excluded
      Row r; r.v=v;r.m=V(x.begin(),x.begin()+v+1);r.ka=ka;r.la=la;r.al.assign(L,0);r.be.assign(L,0);
      for(int i=0;i<u;i++){r.al[use[i]]=x[v+1+i];r.be[use[i]]=x[v+1+u+i];} f(r);});
  }}
// first two rows: r1 of level k, r2 of level k+1
template<class F> void start(int k,F f){ for(int ka=0;ka<P;ka++)for(int la=0;la<P;la++)for(int t=0;t<=P;t++){ int al=t<P?1:0, th=t<P?t:1; 
   // unknown x_0..x_{k+1}; a_j from the first relation (al=1) or the second (al=0)
   int n=k+2; vector<V> M; for(int j=J0;j<=k;j++){V e(n,0); if(al){e[j+1]=md(j+1-th);e[j]=md(-la+(long)th*ka);} else {e[j+1]=1;e[j]=md(-ka);} M.push_back(e);} if(J0==1){V e(n,0);e[0]=1;M.push_back(e);}
   auto B=null_space(M,n); if(B.empty())continue; assert(B.size()<=3);
   proj(B.size(),[&](const V&c){V x(n,0);for(size_t i=0;i<B.size();i++)for(int q=0;q<n;q++)x[q]=(x[q]+c[i]*B[i][q])%P; V a(k+1,0);
     for(int j=J0;j<=k;j++) a[j]=al?md(x[j+1]-(long)ka*x[j]):md((long)(j+1)*x[j+1]-(long)la*x[j]);
     if(zero3(a,k))return; Ch ch; ch.push_back(Row{k,a,-1,-1,V(),V()}); ch.push_back(Row{k+1,x,ka,la,V{al},V{th}}); f(ch);});
 }}
// levels: level of each row; zr[i]: apply the zero rule to row i with K = its level
map<string,long> found; vector<long> cnt; 
void rec(Ch&ch,const V&lev,const V&zr,void(*leaf)(const Ch&)){ size_t i=ch.size(); cnt[i]++; if(i==lev.size()){leaf(ch);return;}
  extend(ch,lev[i],[&](const Row&r){ if(zr[i]&&zero3(r.m,lev[i]))return; ch.push_back(r); rec(ch,lev,zr,leaf); ch.pop_back(); }); }
long run(const char*name,int type,V lev,V zr,void(*leaf)(const Ch&)){ J0=type; cnt.assign(lev.size()+2,0); found.clear(); assert(lev[1]==lev[0]+1);
  start(lev[0],[&](Ch&ch){ if(zr[1]&&zero3(ch[1].m,lev[1]))return; rec(ch,lev,zr,leaf); });
  printf("%-58s chains with 2,3,... rows:",name); for(size_t i=2;i<=lev.size();i++)printf(" %ld",cnt[i]); puts(""); for(auto&x:found)printf("      %s : %ld\n",x.first.c_str(),x.second); fflush(stdout); return cnt[lev.size()]; }
void none(const Ch&){}
void fam(const Ch&c){ // classify r_2 by theta and xi (first type letter), kappa_2
  int al=c[1].al[0],th=c[1].be[0]; char s[100]; if(!al)snprintf(s,100,"alpha=0"); else {int xi=md(c[1].la-(long)th*c[1].ka); snprintf(s,100,"theta=%d xi%s0 kappa2%s0",th>P/2+2?th-P:th,xi?"!=":"=",c[1].ka?"!=":"=");} found[s]++; }
// ---- openings: all rows from the first relevant stage on; dimensions of F_k recomputed from the definition ----
#include <random>
#include <algorithm>
mt19937 rng(1); long nodes; 
vector<int> dims(const Ch&ch,int K){ // columns in the basis of rows: y -> (r_i y); z-part: type O uses w = Dz (moment 1), type N uses z (moment 0)
  int L=ch.size(); auto mul=[&](bool isA,const V&y){V o(L);for(int i=0;i<L;i++){long s=(long)(isA?ch[i].ka:ch[i].la)*y[i];for(int l=0;l<i;l++)s+=(long)(isA?ch[i].al[l]:ch[i].be[l])*y[l];o[i]=md(s);}return o;};
  Ech F; vector<V> fresh; vector<int> out; V pw(L); for(int i=0;i<L;i++)pw[i]=ch[i].m[J0];
  for(int k=J0;k<K;k++){ vector<V> cand; for(auto&y:fresh){cand.push_back(mul(1,y));cand.push_back(mul(0,y));} V a=mul(1,pw),b=mul(0,pw),e(L); for(int i=0;i<L;i++)e[i]=md((long)(k+1)*a[i]-b[i]); cand.push_back(e); pw=b;
    fresh.clear(); for(auto&y:cand)if(F.add(y))fresh.push_back(y); out.push_back(F.b.size()); } return out; } // dim F_{J0+1},...,F_K
bool diagonalizable(const Ch&ch){ int L=ch.size(); Ech all; int tot=0; V seen; for(auto&r:ch){ if(count(seen.begin(),seen.end(),r.la))continue; seen.push_back(r.la);
   vector<V> M; for(int c=0;c<L;c++){V e(L,0);for(int i=0;i<L;i++)e[i]=i==c?md(ch[i].la-r.la):(c<i?ch[i].be[c]:0);M.push_back(e);} tot+=null_space(M,L).size(); } return tot==L; }
bool dfs(Ch&ch,const V&lev,long budget){ if(++nodes>budget)return false; if(ch.size()==lev.size())return diagonalizable(ch);
  vector<Row> opt; extend(ch,lev[ch.size()],[&](const Row&r){opt.push_back(r);}); shuffle(opt.begin(),opt.end(),rng); int tried=0;
  for(auto&r:opt){ if(++tried>6)break; ch.push_back(r); if(dfs(ch,lev,budget))return true; ch.pop_back(); if(nodes>budget)return false;} return false; }
void opening(const char*name,int type,V lev,int K,int tries){ J0=type; cnt.assign(50,0); int best=0; 
  for(int t=0;t<tries;t++){ Ch ch; nodes=0; int ka=1+rng()%(P-1); Row u; u.v=lev[0]; u.ka=ka; 
    if(type==1){ assert(lev[0]==2); u.m=V{0,1,ka}; u.la=md(2*ka);} else { assert(lev[0]==1); u.m=V{1,ka}; u.la=ka; } ch.push_back(u);
    if(dfs(ch,lev,4000)){ auto d=dims(ch,K); printf("%s: found after %d tries; dim F_%d..F_%d =",name,t+1,J0+1,K); for(int x:d)printf(" %d",x); printf(" ; diagonal of A / D:"); for(auto&r:ch)printf(" %d/%d",r.ka,r.la); puts(""); fflush(stdout); return; } }
  printf("%s: none found in %d random tries (no conclusion)\n",name,tries); fflush(stdout); }
// ---- O, dimensions 1,2,3,5,6 of F_3..F_7.  Rows s1,s2,s3,s4 (levels 3,4,5,5), r1 (level 6), r2,r3,r4 (level 7).
// Upper part: all r1 that continue to r4.  Lower part: all spaces <s3,s4> on the moments 1..5.  They meet if r1(A-kappa), r1(D-lam) lie in <s3,s4>.
#include <set>
set<V> tops; void top(const Ch&c){ V m=c[0].m; int iv=0; for(int x:m)if(x){iv=inv_[x];break;} for(auto&x:m)x=x*iv%P; tops.insert(m); }
map<pair<V,V>,set<pair<V,int>>> low; long nlow; // reduced echelon basis of <s3,s4> -> {(s3 normalized, lam of s4)}
V normal(V x){int iv=0;for(int y:x)if(y){iv=inv_[y];break;}for(auto&y:x)y=y*iv%P;return x;}
bool rref(V a,V b,pair<V,V>&o){ int p=0; while(p<(int)a.size()&&!a[p]&&!b[p])p++; if(p==(int)a.size())return false; if(!a[p])swap(a,b); a=normal(a); int f=b[p]; for(size_t k=0;k<a.size();k++)b[k]=md(b[k]-(long)f*a[k]);
  int q=0; while(q<(int)b.size()&&!b[q])q++; if(q==(int)b.size())return false; b=normal(b); f=a[q]; for(size_t k=0;k<a.size();k++)a[k]=md(a[k]-(long)f*b[k]); o={a,b}; return true; }
void bottom(const Ch&c){ nlow++; pair<V,V> o; bool ind=rref(c[2].m,c[3].m,o); if(!ind)return; low[o].insert({normal(c[2].m),c[3].la}); }
long meet(){ tops.clear(); low.clear(); nlow=0; run("O, upper part: growth one at k=6, rows r1..r4",1,{6,7,7,7},{1,0,0,0},top); run("O, lower part: rows s1,s2,s3,s4",1,{3,4,5,5},{1,1,0,0},bottom);
  long pairs=0,hits=0,sameD=0; for(auto&a:tops)for(int ka=0;ka<P;ka++)for(int la=0;la<P;la++){ V G(6,0),H(6,0); for(int j=1;j<=5;j++){G[j]=md(a[j+1]-(long)ka*a[j]);H[j]=md((long)(j+1)*a[j+1]-(long)la*a[j]);}
     pair<V,V> o; if(!rref(G,H,o)){puts("dependent");return 1;} pairs++; auto it=low.find(o); if(it==low.end())continue;
     for(auto&x:it->second){ hits++; if(x.second!=la){sameD++;continue;} // lam equal: need H in <s3>
        if(normal(H)==x.first)sameD++; } }
  printf("O, dimensions 1,2,3,5,6 of F_3..F_7: %zu rows r1, %zu spaces <s3,s4> (%ld chains), %ld (r1,kappa,lam); meeting %ld, allowed by diagonal D %ld (expect 0)\n",tops.size(),low.size(),nlow,pairs,hits,sameD); return sameD; }
int main(int c,char**v){ P=c>1?atoi(v[1]):11; for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv_[i]=j; printf("P=%d\n",P);
  if(c>2){ int tr=atoi(v[2]); // openings: levels of the rows that belong to the stated dimensions
    opening("O, want 1,2,3,5 for F_3..F_6",1,{2,3,4,5,5,6,6,6},6,tr);
    opening("O, want 1,2,3,5,7 for F_3..F_7",1,{2,3,4,5,5,6,6,7,7,7},7,tr);
    opening("O, want 1,2,3,5,7,9 for F_3..F_8",1,{2,3,4,5,5,6,6,7,7,8,8,8},8,tr);
    opening("N, want 1,2,3,5 for F_2..F_5",0,{1,2,3,4,4,5,5,5},5,tr);
    opening("N, want 1,2,3,5,7 for F_2..F_6",0,{1,2,3,4,4,5,5,6,6,6},6,tr);
    return 0; }
  long t=0;
  run("O, growth one at k=6: rows r1..r4",1,{6,7,7,7},{1,0,0,0},fam);
  t+=run("O, growth one at k=7: rows r1..r5 (expect 0)",1,{7,8,8,8,8},{1,0,0,0,0},none);
  t+=run("N, growth one at k=6: rows r1..r5 (expect 0)",0,{6,7,7,7,7},{1,0,0,0,0},none);
  t+=run("O, growth one at k=5 and 6 (expect 0)",1,{5,6,7,7,7},{1,1,0,0,0},none);
  t+=run("N, growth one at k=4 and 5 (expect 0)",0,{4,5,6,6,6},{1,1,0,0,0},none);
  t+=run("O, growth one at k=3,4,5 (expect 0)",1,{3,4,5,6,6},{1,1,1,0,0},none);
  t+=meet();
  puts(t==0?"all expected exclusions hold":"VIOLATION"); return t!=0; }
