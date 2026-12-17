// Linear algebra over F_q, polynomials, and the test of the three middle stages (NOTES.md, Section 5).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std; typedef long long ll; typedef vector<int> V; typedef vector<V> Mat;
static int q; static int inv_[4096]; static ll fac[20],ifac[20];
static int md(ll a){ a%=q; return a<0?a+q:a; }
static int rref(Mat&M,int nc,V&piv){ int r=0; piv.clear(); for(int c=0;c<nc&&r<(int)M.size();c++){ int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0) continue; swap(M[p],M[r]); int iv=inv_[M[r][c]]; for(int&v:M[r]) v=(ll)v*iv%q; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ int f=q-M[i][c]; for(size_t k=0;k<M[i].size();k++) M[i][k]=(M[i][k]+(ll)f*M[r][k])%q; } piv.push_back(c); r++; } M.resize(r); return r; }
static Mat nullsp(Mat E,int nv){ V piv; rref(E,nv,piv); Mat N; vector<char> is(nv,0); for(int c:piv) is[c]=1; for(int f=0;f<nv;f++) if(!is[f]){ V v(nv,0); v[f]=1; for(size_t i=0;i<piv.size();i++) v[piv[i]]=md(-E[i][f]); N.push_back(v);} return N; }
// polynomials: coefficient vectors, index j-1 <-> t^j, length 8
static V pad(V v){ v.resize(9,0); return v; }
static V J(const V&f){ V g(9,0); for(int j=1;j<9;j++) g[j]=(ll)f[j-1]*inv_[j+1]%q; return g; }
static V T(const V&f){ V g(9,0); for(int j=1;j<9;j++) g[j]=f[j-1]; return g; }
static V lin(int a,const V&f,int b,const V&g){ V h(9); for(int i=0;i<9;i++) h[i]=((ll)a*f[i]+(ll)b*g[i])%q; return h; }
static int B(int i,int j){ return fac[i]*fac[j]%q*ifac[i+j+1]%q; }      // int t^i (1-t)^j, i+j <= 14
static V func(const V&f,int k){ V r(k); for(int j=1;j<=k;j++){ ll a=0; for(int i=1;i<=9;i++) if(f[i-1]){ if(i+j>15){fprintf(stderr,"degree\n");exit(1);} a+=(ll)f[i-1]*B(i,j); } r[j-1]=a%q; } return r; }   // g -> int f(t) g(1-t), g in V_k
static string key(Mat M,int nc){ V p; rref(M,nc,p); string s; for(auto&v:M) for(int i=0;i<nc;i++){ s.push_back(v[i]&255); s.push_back(v[i]>>8);} return s; }
static int Q=7;                        // top order; "M7", "M6" below are the functionals of the rows of order Q and Q-1
struct End{ Mat M7,M6; string path; };
static Mat sc(const Mat&M,int c){ Mat N=M; for(auto&v:N){ ll p=1; for(int&a:v){ p=p*c%q; a=a*p%q; } } return N; }
// The three middle stages. Y = L7/W (dimension 3) with the operators C (t) and A (J): known on the image of U and, by duality, against the image of U'.
// returns 1 if matrices C, A exist that are diagonal and strictly lower triangular in a common ordered basis, 0 if not, 2 if too many free entries
static int acyc(const Mat&a){ int p[3]={0,1,2}; do{ if(!a[p[0]][p[1]]&&!a[p[0]][p[2]]&&!a[p[1]][p[2]]&&!a[0][0]&&!a[1][1]&&!a[2][2]) return 1; }while(next_permutation(p,p+3)); return 0; }
static Mat mul(const Mat&a,const Mat&b){ Mat c(a.size(),V(b[0].size())); for(size_t i=0;i<a.size();i++) for(size_t j=0;j<b[0].size();j++){ ll s=0; for(size_t k=0;k<b.size();k++) s+=(ll)a[i][k]*b[k][j]; c[i][j]=s%q; } return c; }
static bool inv3(const Mat&a,Mat&b){ Mat m(3,V(6,0)); for(int i=0;i<3;i++){ for(int j=0;j<3;j++) m[i][j]=a[i][j]; m[i][3+i]=1; } V p; rref(m,6,p); if(p.size()<3||p[2]!=2) return false; b.assign(3,V(3)); for(int i=0;i<3;i++) for(int j=0;j<3;j++) b[i][j]=m[i][3+j]; return true; }
static bool good(const Mat&C,const Mat&A){ // A nilpotent?
  Mat A3=mul(A,mul(A,A)); for(auto&r:A3) for(int x:r) if(x) return false;
  vector<Mat> Es; int tot=0; for(int y=0;y<q&&tot<3;y++){ Mat D=C; for(int i=0;i<3;i++) D[i][i]=md(D[i][i]-y); Mat N=nullsp(D,3); if(N.size()){ Es.push_back(N); tot+=N.size(); } } if(tot<3) return false; if(Es.size()==1) return true;
  auto test=[&](const V&a,const V&b,const V&c){ Mat S(3,V(3)),I; for(int i=0;i<3;i++){ S[i][0]=a[i]; S[i][1]=b[i]; S[i][2]=c[i]; } if(!inv3(S,I)) return false; return acyc(mul(I,mul(A,S)))==1; };
  if(Es.size()==3) return test(Es[0][0],Es[1][0],Es[2][0]); int k=Es[0].size()==2?0:1; Mat E=Es[k]; V c=Es[1-k][0]; Mat P; for(int a=0;a<q;a++){ V v(3); for(int i=0;i<3;i++) v[i]=(E[0][i]+(ll)a*E[1][i])%q; P.push_back(v);} P.push_back(E[1]); for(auto&a:P) for(auto&b:P) if(a!=b&&test(a,b,c)) return true; return false; }
static int middle(const Mat&L7,const Mat&R7,const vector<V>&U,const vector<V>&Up){ // coordinates of Y: pairing with three elements g_k of R7 independent modulo the kernel; of Y*: values on f_k in L7
  auto pr=[&](const V&f,const V&g){ ll s=0; for(int a=1;a<=7;a++) if(f[a-1]) for(int b=1;b<=7;b++) s=(s+(ll)f[a-1]*g[b-1]%q*B(a,b))%q; return (int)s; };
  Mat P; for(auto&f:L7){ V v; for(auto&g:R7) v.push_back(pr(f,g)); P.push_back(v);} Mat M=P; V pc; if(rref(M,R7.size(),pc)!=3) return 0; Mat Pt(R7.size(),V(L7.size())); for(size_t i=0;i<L7.size();i++) for(size_t j=0;j<R7.size();j++) Pt[j][i]=P[i][j]; V pf; rref(Pt,L7.size(),pf);
  Mat G(3,V(3)),Gi; for(int i=0;i<3;i++) for(int k=0;k<3;k++) G[k][i]=P[pf[i]][pc[k]]; if(!inv3(G,Gi)) return 0;      // column i of G: coordinates of f_i
  auto col=[&](const V&f){ V v(3); for(int k=0;k<3;k++) v[k]=pr(f,R7[pc[k]]); return v; }; auto row=[&](const V&g){ V w(3); for(int i=0;i<3;i++) w[i]=pr(L7[pf[i]],g); Mat r=mul(Mat{w},Gi); return r[0]; };   // row with row*col(f_i) = <f_i,g>
  Mat sol[2]; V part[2]; for(int o=0;o<2;o++){ Mat E; for(auto&u:U){ V x=col(u), z=col(o?J(u):T(u)); for(int i=0;i<3;i++){ V e(10,0); for(int j=0;j<3;j++) e[3*i+j]=x[j]; e[9]=z[i]; E.push_back(e);} } for(auto&g:Up){ V x=row(g), z=row(o?J(g):lin(1,g,q-1,T(g))); for(int j=0;j<3;j++){ V e(10,0); for(int i=0;i<3;i++) e[3*i+j]=x[i]; e[9]=z[j]; E.push_back(e);} } V p; rref(E,10,p); if(!p.empty()&&p.back()==9) return 0; part[o].assign(9,0); for(size_t i=0;i<p.size();i++) part[o][p[i]]=E[i][9]; Mat H; for(auto e:E){ e.resize(9); H.push_back(e);} if(H.empty()) H.push_back(V(9,0)); sol[o]=nullsp(H,9); }
  if(sol[0].size()>2||sol[1].size()>2) return 2; auto mk=[&](int o,int z){ V v=part[o]; for(auto&s:sol[o]){ int f=z%q; z/=q; for(int i=0;i<9;i++) v[i]=(v[i]+(ll)f*s[i])%q; } Mat m(3,V(3)); for(int i=0;i<9;i++) m[i/3][i%3]=v[i]; return m; }; int nC=1,nA=1; for(size_t i=0;i<sol[0].size();i++) nC*=q; for(size_t i=0;i<sol[1].size();i++) nA*=q;
  vector<Mat> As; for(int z=0;z<nA;z++){ Mat A=mk(1,z),A3=mul(A,mul(A,A)); bool n=true; for(auto&r:A3) for(int x:r) if(x) n=false; if(n) As.push_back(A);} for(int z=0;z<nC;z++){ Mat C=mk(0,z); for(auto&A:As) if(good(C,A)) return 1; } return 0; }
static void init(){ inv_[1]=1; for(int i=2;i<q;i++) inv_[i]=(ll)(q-q/i)*inv_[q%i]%q; fac[0]=ifac[0]=1; for(int i=1;i<17;i++){ fac[i]=fac[i-1]*i%q; ifac[i]=ifac[i-1]*inv_[i%q]%q; } }
static void readends(const char*fn,vector<End>&L){ FILE*f=fopen(fn,"r"); if(!f){perror(fn);exit(1);} static char buf[1<<16]; while(fgets(buf,sizeof buf,f)){ string s(buf); End e; size_t p=s.find('|'); e.path=s.substr(0,p); char*c=&s[p+1]; auto rd=[&](){ return (int)strtol(c,&c,10); }; rd(); int r=rd(); for(int i=0;i<r;i++){ V v(Q); for(int&x:v) x=rd(); e.M7.push_back(v);} c=strchr(c,'|')+1; rd(); r=rd(); for(int i=0;i<r;i++){ V v(Q-1); for(int&x:v) x=rd(); e.M6.push_back(v);} L.push_back(e);} fclose(f); }
