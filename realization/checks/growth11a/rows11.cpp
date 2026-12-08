// Test of Lemmas 2 and 3 of growth11/NOTES.md modulo P.  Own model, from the statements:
// a row of Z = R_k(s) is the vector of its entries at the last stages (K^m).  C = diag(nodes).  W = R_(k+1): one row w_i per beta or rho stage, Y = R_(k+2): per rho.
// Imposed: wA in Z ends before w; A injective on W; for rho rows f: fA, fC in W and fCA = fAC+fA^2.  Nothing else (no functionals).
// For a new rho stage with node c: f = (f',1), f' normalized to 0 at the earlier rho stages, f'(C-c) in W, h = fA in W, c h+(f'(C-c))A-hC-hA = 0: linear.
// Usage: rows11 P PREFIX SAMPLES SEED MAXTRY [noinj].  PREFIX: A = alpha, B = beta, R = rho; then rho stages are added while possible.
// Stops after SAMPLES prefixes or 14 s. "cut off": the search of the tail of a prefix was stopped after 1000 states, so it was not complete.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <random>
#include <map>
#include <ctime>
using namespace std; typedef vector<int> V; typedef vector<V> Mt;
int P; mt19937 rng; bool noinj = false; int MAXTRY = 30; long budget; int inv_[200];
int rnd(){ return rng()%P; }
int elim(Mt&M,int n,V&piv){ int r=0; piv.clear(); for(int c=0;c<n&&r<(int)M.size();c++){ int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0) continue; swap(M[r],M[p]); int v=inv_[M[r][c]]; for(int j=0;j<n;j++) M[r][j]=M[r][j]*v%P;
  for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ int q=P-M[i][c]; for(int j=0;j<n;j++) M[i][j]=(M[i][j]+q*M[r][j])%P; } piv.push_back(c); r++; } M.resize(r); return r; }
Mt null(Mt M,int n){ V piv; elim(M,n,piv); vector<char> is(n,0); for(int p:piv) is[p]=1; Mt o; for(int f=0;f<n;f++) if(!is[f]){ V v(n,0); v[f]=1; for(size_t i=0;i<piv.size();i++) v[piv[i]]=(P-M[i][f])%P; o.push_back(v);} return o; }
struct S{ int m=0; string ty; V c; Mt w, wa; V pos; };            // w[i]: row with last stage pos[i], wa[i] = w[i]A, length m (padded on use)
int at(const V&v,int j){ return j<(int)v.size()?v[j]:0; }
bool inSpan(Mt B,const V&x,int n){ V p; for(auto&b:B) b.resize(n,0); int r=elim(B,n,p); V y=x; y.resize(n,0); B.push_back(y); return elim(B,n,p)==r; }
bool injOK(const S&s,const V&h){ if(noinj){ for(int x:h) if(x) return true; return false; } if(s.w.empty()){ for(int x:h) if(x) return true; return false; } return !inSpan(s.wa,h,s.m); }
S add(const S&s,char t,int c,const V&f,const V&h){ S q=s; q.ty+=t; q.c.push_back(c); q.m++; if(t!='A'){ V g=f; g.resize(s.m,0); g.push_back(1); q.w.push_back(g); q.wa.push_back(h); q.pos.push_back(s.m);} return q; }
// all (c, f', h) for a new rho stage
void rhos(const S&s, vector<pair<int,pair<V,V>>>&out){ int m=s.m, nw=s.w.size(); if(!nw) return; vector<int> fr; for(int j=0;j<m;j++) if(s.ty[j]!='R') fr.push_back(j); int nf=fr.size();
  // W as kernel: u in W iff u = sum a_i w_i.  unknowns: f'(nf), a(nw), b(nw): f'(C-c) = sum a w; h = sum b w
  for(int c=0;c<P;c++){ int n=nf+2*nw; Mt E; for(int j=0;j<m;j++){ V r(n,0); for(int i=0;i<nf;i++) if(fr[i]==j) r[i]=(s.c[j]-c+P)%P; for(int i=0;i<nw;i++) r[nf+i]=(P-at(s.w[i],j))%P; E.push_back(r);
      V q(n,0); for(int i=0;i<nw;i++){ q[nf+i]=at(s.wa[i],j); int x=at(s.w[i],j); q[nf+nw+i]=(((c-s.c[j]+P)*x-at(s.wa[i],j))%P+P)%P; } E.push_back(q); }
    Mt N=null(E,n); int d=N.size(); if(!d) continue; double tot=1; for(int i=0;i<d;i++) tot*=P; bool full=tot<=MAXTRY; int T=full?(int)tot:MAXTRY;
    for(int k=0;k<T;k++){ V co(d); int z=k; for(int i=0;i<d;i++){ if(full){co[i]=z%P; z/=P;} else co[i]=rnd(); }
      V x(n,0); for(int i=0;i<d;i++) if(co[i]) for(int j=0;j<n;j++) x[j]=(x[j]+co[i]*N[i][j])%P; V f(m,0),h(m,0); for(int i=0;i<nf;i++) f[fr[i]]=x[i]; for(int i=0;i<nw;i++) for(int j=0;j<m;j++) h[j]=(h[j]+x[nf+nw+i]*at(s.w[i],j))%P;
      if(!injOK(s,h)) continue; out.push_back({c,{f,h}}); } } }
map<int,long> hist; int best=0; S bestS;
void note(const S&s){ if(s.m>best){best=s.m; bestS=s;} }
int tail(const S&s,int cap){ note(s); int r=s.m; if(s.m>=cap||budget--<0) return r; vector<pair<int,pair<V,V>>> o; rhos(s,o); shuffle(o.begin(),o.end(),rng); for(auto&x:o){ r=max(r,tail(add(s,'R',x.first,x.second.first,x.second.second),cap)); if(budget<0) break; } return r; }
bool build(const S&s,const string&pre,size_t i,S&out){ if(i==pre.size()){out=s;return true;} char t=pre[i]; if(budget--<0) return false;
  if(t=='A') return build(add(s,'A',rnd(),V(),V()),pre,i+1,out);
  if(t=='B'){ for(int k=0;k<4;k++){ V f(s.m,0),h(s.m); for(int j=0;j<s.m;j++){ if(s.ty[j]=='A') f[j]=rnd(); h[j]=rng()%2?rnd():0; } if(!injOK(s,h)) continue; if(build(add(s,'B',rnd(),f,h),pre,i+1,out)) return true; } return false; }
  vector<pair<int,pair<V,V>>> o; rhos(s,o); shuffle(o.begin(),o.end(),rng); for(size_t k=0;k<o.size()&&k<40;k++){ if(build(add(s,'R',o[k].first,o[k].second.first,o[k].second.second),pre,i+1,out)) return true; if(budget<0) break; } return false; }
int main(int c,char**v){ P=atoi(v[1]); string pre=v[2]; long n=atol(v[3]); rng.seed(atoi(v[4])); MAXTRY=atoi(v[5]); noinj=c>6; for(int a=1;a<P;a++) for(int b=1;b<P;b++) if(a*b%P==1) inv_[a]=b; long ok=0,cut=0;
  long k=0; for(;k<n;k++){ if(clock()/CLOCKS_PER_SEC>=14) break; S s,o; budget=3000; if(!build(s,pre,0,o)) continue; ok++; budget=1000; int r=tail(o,14); if(budget<0) cut++; hist[r]++; }
  printf("P=%d %s%s: %ld of %ld prefixes built, %ld cut off; rows reached:",P,pre.c_str(),noinj?" (control: A not injective)":"",ok,k,cut); for(auto&h:hist) printf(" %d:%ld",h.first,h.second); printf("\n"); }
