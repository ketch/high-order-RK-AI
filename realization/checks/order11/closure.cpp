// Independent test of Theorem 2 of realization/order11/PROOF.md over GF(q), q = p or p^2 <= 256.   c++ -O2 -std=c++17 -o closure closure.cpp
// usage: ./closure p e eps m k mode N seed [exc] [tri]
//   q = p^e; eps = type; m = shift; k = degree; mode = 0 exhaustive, 1 random (N prefixes); exc = 1: coordinate 1 is an exceptional row (type 0);
//   tri = 1: D lower triangular instead of diagonal (control: shows what diagonality is used for).
// Question: is there a datum, separated through degree k, with dim F_j = j - eps for all j <= k?
// Every coordinate is a vector V of values on words: V[w] = (w z)_i. Words are heap indices: empty = 1, A w = 2i, D w = 2i+1 for w = i.
//   V[1] = zeta, V[2i] = sum_j a_j V_j[i], V[2i+1] = d V[i].  M_e[w] = coefficient of x^e in w^1.
//   dim S_j = rank(V_1..V_r, M_0..M_j on words of length <= j) = j+1+dim F_j, nondecreasing in r, by at most 1 per coordinate.
// If dim F_j already has its maximal allowed value j-eps, a new coordinate must lie in the span of (V_i, M_e) on length <= j: linear in (zeta, a) for given d.
// Once dim F_k = k-eps, ALL later coordinates are linear solutions; add them until nothing new appears. Separated through k iff rank(V's on length <= k) = 2k+1-eps.
// Rows with the same d differing by earlier rows are equivalent (change of basis), so solutions are taken modulo those.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <random>
#include <algorithm>
using namespace std; typedef unsigned char u8; typedef vector<u8> Vec; typedef vector<Vec> Mat;
#define REQUIRE(c) do{ if(!(c)){ fprintf(stderr,"FAILED %s line %d\n",#c,__LINE__); exit(1);} }while(0)
int p,e,q,eps,m,k,mode,exc,tri; long N; int nw; static u8 ad[256][256],mu[256][256],ng[256],iv[256];
void field(){ q=e==1?p:p*p; REQUIRE(q<=256&&e<=2); int nr=0; if(e==2) for(nr=2;nr<p;nr++){bool sq=false; for(int i=1;i<p;i++) if(i*i%p==nr) sq=true; if(!sq) break;}
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){int a0=a%p,a1=a/p,b0=b%p,b1=b/p; ad[a][b]=(a0+b0)%p+p*((a1+b1)%p); mu[a][b]=(a0*b0+nr*a1*b1)%p+p*((a0*b1+a1*b0)%p);}
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){ if(!ad[a][b]) ng[a]=b; if(mu[a][b]==1) iv[a]=b; } }
int len(int i){int l=0; while(i>1){i/=2;l++;} return l;}
// echelon form kept incrementally
struct Ech{ Mat r; vector<int> pv; bool reduce(Vec&v)const{ for(size_t i=0;i<r.size();i++){u8 c=v[pv[i]]; if(c){u8 n=ng[c]; const u8*t=mu[n]; for(size_t j=pv[i];j<v.size();j++) v[j]=ad[v[j]][t[r[i][j]]];}} for(u8 x:v) if(x) return true; return false;}
  bool add(Vec v){ if(!reduce(v)) return false; int j=0; while(!v[j]) j++; u8 c=iv[v[j]]; for(auto&x:v) x=mu[c][x];
    size_t pos=0; while(pos<pv.size()&&pv[pos]<j) pos++; r.insert(r.begin()+pos,v); pv.insert(pv.begin()+pos,j); return true;} };
Vec cut(const Vec&v,int j){ return Vec(v.begin(),v.begin()+(1<<(j+1))); }
Vec coef; Vec Mrow(int deg,int j){ Vec v(1<<(j+1),0); for(int i=1;i<(1<<(j+1));i++) if(len(i)==deg) v[i]=coef[i]; return v; }
Ech span(const Mat&V,int j,bool withM){ Ech E; if(withM) for(int d=0;d<=j;d++) E.add(Mrow(d,j)); for(auto&v:V) E.add(cut(v,j)); return E; }
// nullspace of columns: given list of vectors B_u (unknown u), all c with sum c_u B_u = 0
Mat relations(const Mat&B){ int n=B.size(); if(!n) return {}; int L=B[0].size(); Ech E; Mat out; // augmented elimination
  for(int u=0;u<n;u++){ Vec v=B[u]; v.resize(L+n,0); v[L+u]=1; E.reduce(v); bool nz=false; for(int j=0;j<L;j++) if(v[j]) nz=true;
    if(nz) E.add(v); else out.push_back(Vec(v.begin()+L,v.end())); } return out; }
struct Unk{ Mat full; }; // full value vectors of the unknown basis (zeta; a_j; [tri] beta_j)
Mat unknowns(const Mat&V,int d){ Mat U; int r=V.size(); for(int t=0;t<1+r*(1+tri);t++){ Vec v(nw,0); if(t==0) v[1]=1;
    for(int i=1;i<nw/2;i++){ v[2*i]=(t>=1&&t<=r)?V[t-1][i]:0; v[2*i+1]=mu[d][v[i]]; if(t>r) v[2*i+1]=ad[v[2*i+1]][V[t-1-r][i]]; } U.push_back(v);} return U; }
Vec comb(const Mat&U,const Vec&c){ Vec v(nw,0); for(size_t t=0;t<U.size();t++) if(c[t]) for(int i=0;i<nw;i++) v[i]=ad[v[i]][mu[c[t]][U[t][i]]]; return v; }
Mat solve(const Mat&U,const Ech*R,int j){ if(!R){ Mat I; for(size_t t=0;t<U.size();t++){Vec c(U.size(),0); c[t]=1; I.push_back(c);} return I; } Mat B; for(auto&u:U){Vec v=cut(u,j); R->reduce(v); B.push_back(v);} return relations(B); }
map<int,long> hist, unsat; long cnt=0, skipped=0; mt19937_64 rng;
bool hasExc(const Mat&V){ // some combination of the coordinates vanishing on all nonempty words of length <= r+1, not on the empty word
  Mat B; for(auto&v:V){Vec w=v; w[1]=0; B.push_back(w);} Mat R=relations(B); for(auto&c:R){ u8 s=0; for(size_t i=0;i<V.size();i++) s=ad[s][mu[c[i]][V[i][1]]]; if(s) return true;} return false; }
// The row equal to 1 on the empty word and 0 elsewhere (an exceptional row) is always admissible here (it is M_0). So the closure rank is an upper
// bound for data without exceptional row.
int closure(Mat V){ Ech R=span(V,k,true); REQUIRE((int)R.r.size()==2*k+1-eps); Ech S=span(V,k,false); Mat W; // W: independent rows on length <= k
  { Ech T; for(auto&v:V) if(T.add(cut(v,k))) W.push_back(v); }
  bool ch=true; while(ch&&(int)S.r.size()<2*k+1-eps){ ch=false; for(int d=0;d<q;d++){ Mat U=unknowns(W,d); for(auto&c:solve(U,&R,k)){ Vec v=comb(U,c); if(S.add(cut(v,k))){ W.push_back(v); ch=true; break; } } } }
  return S.r.size(); }
struct St{ Mat V; vector<int> d; Mat par; };
int satur(const Mat&V){ int b=0; for(int j=1;j<=k;j++){ int f=(int)span(V,j,true).r.size()-(j+1); REQUIRE(f<=j-eps); if(f==j-eps) b=j; } return b; }
bool irreducible(const Mat&V){ Ech E; for(auto&v:V) if(!E.add(v)) return false; return true; }
void finish(const St&s){ cnt++; hist[closure(s.V)]++; }
void step(const St&s); 
void extend(const St&s,int d,const Mat&U,const Vec&c){ St t=s; Vec v=comb(U,c); t.V.push_back(v); t.d.push_back(d); Vec pc=c; t.par.push_back(pc); if(!irreducible(t.V)) return;
  if(eps==0&&!exc&&hasExc(t.V)){ skipped++; return; } step(t); }
void step(const St&s){ int r=s.V.size(); int b=satur(s.V); if(!exc) REQUIRE(b>=min(r,k)); // Lemma 2
  if(b==k){ finish(s); return; } if(r>=k+2){ unsat[b]++; return; }
  Ech R; if(b) R=span(s.V,b,true);
  auto quot=[&](int d,Mat&U,Mat&Q){ U=unknowns(s.V,d); Mat sol=solve(U,b?&R:nullptr,b); Ech T; for(int i=0;i<r;i++) if(s.d[i]==d&&!tri){ Vec x=s.par[i]; x.resize(U.size(),0); T.add(x);} Q.clear(); for(auto&x:sol){ Vec y=x; if(T.reduce(y)){ Q.push_back(y); T.add(y);} } };
  if(mode==0){ for(int d=0;d<q;d++){ Mat U,Q; quot(d,U,Q); int n=Q.size(); for(int lead=0;lead<n;lead++){ long tot=1; for(int i=lead+1;i<n;i++) tot*=q; for(long z=0;z<tot;z++){ long y=z; Vec c=Q[lead]; for(int i=lead+1;i<n;i++){ int a=y%q; y/=q; for(size_t t=0;t<c.size();t++) c[t]=ad[c[t]][mu[a][Q[i][t]]]; } extend(s,d,U,c);} } } }
  else for(int tr=0;tr<200;tr++){ int d=rng()%3==0?s.d[rng()%r]:(rng()%6==0?0:rng()%q); Mat U,Q; quot(d,U,Q); if(Q.empty()) continue; Vec c(U.size(),0); for(auto&x:Q){ int a=rng()%4==0?0:rng()%q; for(size_t t=0;t<c.size();t++) c[t]=ad[c[t]][mu[a][x[t]]]; } bool nz=false; for(u8 x:c) nz|=x; if(!nz) continue; long c0=cnt+skipped; extend(s,d,U,c); if(cnt+skipped>c0) return; } }
int main(int c,char**v){ REQUIRE(c>=9); p=atoi(v[1]);e=atoi(v[2]);eps=atoi(v[3]);m=atoi(v[4]);k=atoi(v[5]);mode=atoi(v[6]);N=atol(v[7]);rng.seed(atol(v[8])); exc=c>9?atoi(v[9]):0; tri=c>10?atoi(v[10]):0; field(); REQUIRE(m+k+1<p); REQUIRE(!(exc&&eps));
  nw=1<<(k+3); coef.assign(nw,0); coef[1]=1; for(int i=1;i<nw/2;i++){ int l=m+len(i)+1; coef[2*i]=l%p?mu[coef[i]][iv[l%p]]:0; coef[2*i+1]=coef[i]; }
  auto start=[&](int d){ St s; Vec x(nw,0); x[1]=1; for(int i=1;i<nw/2;i++) x[2*i+1]=mu[d][x[i]]; s.V={x}; s.d={d}; s.par={Vec{1}}; step(s); };
  bool z=eps==1||exc; if(mode==0){ if(z) start(0); else for(int d=1;d<q;d++) start(d); } else while(cnt<N) start(z?0:1+rng()%(q-1));
  printf("GF(%d) eps=%d m=%d k=%d %s%s%s: complete prefixes %ld (dropped, exceptional row: %ld); separation needs rank %d; closure ranks",q,eps,m,k,mode?"random":"exhaustive",exc?" EXC":"",tri?" TRIANGULAR-D":"",cnt,skipped,2*k+1-eps);
  for(auto&h:hist) printf(" %d:%ld",h.first,h.second); if(!unsat.empty()){ printf(" | not saturated after k+2 coordinates:"); for(auto&h:unsat) printf(" %d:%ld",h.first,h.second);} puts(""); }
