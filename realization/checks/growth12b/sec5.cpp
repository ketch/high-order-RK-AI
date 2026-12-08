// sec5.cpp: Section 5 of growth12 without its formulas (5.3), (5.4) and 5.3. Exhaustive modulo P in the normal form (5.1), (5.2).
// f1 on V_9 with f1(T-x)(T-y) = eta f1 S^2 on V_7, x != y (this is (5.1)); h1 on V_10 with h1 S = f1 and h1(t) = any number; f2 = h1(T-z)-f1.
// Rows: g1 = f1 S, g2 = f1(T-x), G = f2 T (g3 modulo f2), l1 = g1 S, l2 = g2 S. For every x, y, z, eta (modulo scaling of t) and every f1, h1:
//   required (proved in Section 4 and 5.1): f1, f2, g1, g2, G independent on V_8; f1, g1, g2, l1, l2, G-x2 f2 independent on V_7 for some x2;
//   K_8(18) != 0: h1 is in <f1,f2,g1,g2,G> on V_8; then the rows of R_7(17) have rank 6 on V_7 and one common zero nu.
// Output: the polynomials nu (with x, y, z), all different ones; counts for the statements of 5.2 and 5.3:
//   dim Q_2(nu), dim Q_3(nu), order of nu at 0, x, y != z. tail12 (START list:FILE) then searches the stages 19, 20, ...
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
using namespace std;
#ifndef P
#define P 13
#endif
typedef vector<int> V; static int inv_[P];
static int rk(vector<V> M,vector<int>*pv=0,vector<V>*out=0){ int r=0,n=M.empty()?0:M[0].size(); for(int c=0;c<n&&r<(int)M.size();c++){ int p=r; while(p<(int)M.size()&&!M[p][c]) p++; if(p==(int)M.size()) continue; swap(M[p],M[r]); int f=inv_[M[r][c]]; for(int&z:M[r]) z=z*f%P; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ int g=P-M[i][c]; for(int j=0;j<n;j++) M[i][j]=(M[i][j]+g*M[r][j])%P; } if(pv) pv->push_back(c); r++; } if(out){ M.resize(r); *out=M; } return r; }
static vector<V> kernel(const vector<V>&M,int n){ vector<int> pv; vector<V> R; rk(M,&pv,&R); vector<V> K; for(int c=0;c<n;c++) if(find(pv.begin(),pv.end(),c)==pv.end()){ V v(n,0); v[c]=1; for(size_t i=0;i<pv.size();i++) v[pv[i]]=(P-R[i][c])%P; K.push_back(v); } return K; }
// functionals: value at t^(j+1) at index j
static V S(const V&f){ V g(f.size()-1); for(size_t j=0;j+1<f.size();j++) g[j]=f[j+1]*inv_[(j+2)%P]%P; return g; }
static V T(const V&f,int c){ V g(f.size()-1); for(size_t j=0;j+1<f.size();j++) g[j]=(f[j+1]+(P-c)*f[j])%P; return g; }
static V cut(V f,int k){ f.resize(k); return f; }
static V lin(const V&a,int s,const V&b){ V r(min(a.size(),b.size())); for(size_t i=0;i<r.size();i++) r[i]=((a[i]+s*b[i])%P+P)%P; return r; }
static V Jq(const V&q){ V r(q.size(),0); for(size_t i=0;i+1<q.size();i++) r[i+1]=q[i]*inv_[(i+2)%P]%P; return r; }
static V Tq(const V&q){ V r(q.size(),0); for(size_t i=0;i+1<q.size();i++) r[i+1]=q[i]; return r; }
static vector<V> Q(const V&q,int n){ vector<V> M={q}; for(int i=0;i<n;i++){ vector<V> N=M; for(auto&p:M){ N.push_back(Jq(p)); N.push_back(Tq(p)); } rk(N,0,&M); M=vector<V>(M); vector<V> R; rk(N,0,&R); M=R; } return M; }
int main(int argc,char**argv){
  inv_[0]=0; for(int a=1;a<P;a++) for(int b=1;b<P;b++) if(a*b%P==1) inv_[a]=b;
  FILE*out=fopen(argv[1],"w"); long n0=0,nind=0,nk0=0,nk=0,bad=0; map<pair<int,int>,long> dims; map<int,long> ord; set<V> seen; long eqz=0;
  set<vector<int>> par;
  for(int x=0;x<P;x++) for(int y=0;y<P;y++) if(x!=y) for(int z=0;z<P;z++) for(int eta=0;eta<P;eta++){
    // scaling t -> s t multiplies x, y, z by s; eta is unchanged. One representative for each orbit
    bool rep=true; for(int s=1;s<P&&rep;s++){ vector<int> a={x,y,z},b={x*s%P,y*s%P,z*s%P}; if(b<a) rep=false; } if(!rep) continue;
    vector<V> E; for(int j=0;j<7;j++){ V e(9,0); int i=j+1; e[j+2]=1; e[j+1]=(e[j+1]+2*P-x-y)%P; e[j]=(e[j]+x*y)%P; e[j+2]=(e[j+2]+(P-eta)*inv_[(i+1)*(i+2)%P])%P; E.push_back(e); }
    vector<V> K=kernel(E,9); int d=K.size(); long N=1; for(int i=0;i<d;i++) N*=P;
    for(long c=1;c<N;c++){ V f1(9,0); long q=c; int lead=0; for(int i=0;i<d;i++){ int a=q%P; q/=P; if(a) lead=a; for(int j=0;j<9;j++) f1[j]=(f1[j]+a*K[i][j])%P; } if(lead!=1) continue;
      for(int h0=0;h0<P;h0++){ n0++;
        V h1(10); h1[0]=h0; for(int j=0;j<9;j++) h1[j+1]=f1[j]*(j+2)%P; V f2=lin(T(h1,z),P-1,f1); V g1=S(f1),g2=T(f1,x),G=T(f2,0),l1=S(g1),l2=S(g2);
        vector<V> R8={cut(f1,8),cut(f2,8),g1,g2,G}; if(rk(R8)<5) continue; vector<V> R7={cut(f1,7),cut(g1,7),cut(g2,7),l1,l2,cut(G,7),cut(f2,7)}; int r7=rk(R7); if(r7<6) continue; { bool ok=false; for(int x2=0;x2<P&&!ok;x2++){ vector<V> A(R7.begin(),R7.begin()+5); A.push_back(cut(lin(G,P-x2,f2),7)); if(rk(A)==6) ok=true; } if(!ok) continue; }
        nind++; R8.push_back(cut(h1,8)); if(rk(R8)==6){ nk0++; continue; } if(r7!=6){ bad++; continue; } nk++; if(x==z||y==z) eqz++;
        V nu=kernel(R7,7)[0]; nu.resize(10,0); int d2=Q(nu,2).size(),d3=Q(nu,3).size(),o=0; while(!nu[o]) o++; dims[{d2,d3}]++; if(d2==6) ord[o+1]++;
        if(d2==6&&seen.insert(nu).second){ fprintf(out,"7:"); for(int j=0;j<7;j++) fprintf(out,"%d%s",nu[j],j<6?",":""); fprintf(out," x=%d,y=%d,z=%d\n",x,y,z); } } } }
  fclose(out);
  printf("P=%d: (x,y,z,eta,f1,h1): %ld, rows independent: %ld, of these K_8(18) = 0: %ld, K_8(18) != 0: %ld (x or y = z: %ld; rank on V_7 not 6: %ld)\n",P,n0,nind,nk0,nk,eqz,bad);
  printf("(dim Q_2(nu), dim Q_3(nu)):"); for(auto&a:dims) printf(" (%d,%d): %ld",a.first.first,a.first.second,a.second); printf("\norder of nu at 0 if dim Q_2 = 6:"); for(auto&a:ord) printf(" %d: %ld",a.first,a.second); printf("\ndifferent nu with dim Q_2 = 6: %zu\n",seen.size()); }
