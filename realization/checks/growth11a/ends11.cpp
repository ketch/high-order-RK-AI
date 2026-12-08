// Test modulo P of Section 5 of growth11/NOTES.md (k = 13, eleven rows, plane U).  Own code.
// Input of the test: the matrices of A, C: W -> Z (dim W = 9, dim Z = 11) in a basis of functionals.  The entry e at a last stage with node c is a functional on Z with
//   e(wC) = c e(w) and e(wA) in the span of the entries at later stages, for w in W.
// The entries at the stages after the last alpha are independent on W, and there are at least 7 of them.  The program adds entries, from the last stage down, over all nodes c in F_P,
// as long as the rank on W grows.  (The conditions only become weaker when entries are added, so the largest rank does not depend on the order.)
// mode K r:  D = k.  Z = <G_0..G_M, s^1..s^r>, M = 10-r, W = ker l in <G_0..G_(M-1), s^1..s^r>, G_iA = G_(i+1), G_iC = G_i+(be-i)G_(i+1), s^lA = s^(l-1), s^lC = l s^(l-1).
// mode 1 d:  D = k-1.  W = <g_0..g_(N-2), (u_1)>, Z = W+<g_(N-1), ep>, N = 11-d; g_iA = g_(i+1)+nu_i ep, g_iC = g_i+(be-i)g_(i+1)+(k+1)nu_i ep, u_1A = mu1 ep, u_1C = (k+1)mu1 ep.
// mode 2 d:  D = k-2.  W = <g_0..g_(N-2), ep, (u_1)>, Z = W+<g_(N-1), ze>, N = 10-d; also epA = ze, epC = mu ep+k ze.
// Usage: ends11 P MODE R BETA(-99 = random) SAMPLES SEED [rows]     be = -2 is the value that occurs for the planes (planes11.py and CHECK.md).
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <random>
using namespace std; typedef vector<int> V; typedef vector<V> Mt; int P; int iv[400]; mt19937 rng; int rnd(){return rng()%P;} int md(long x){ x%=P; return x<0?x+P:x; }
int elim(Mt&M,int n,V&piv){ int r=0; piv.clear(); for(int c=0;c<n&&r<(int)M.size();c++){ int p=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){p=i;break;} if(p<0) continue; swap(M[r],M[p]); int v=iv[M[r][c]]; for(int&x:M[r]) x=x*v%P; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){int q=P-M[i][c]; for(int j=0;j<n;j++) M[i][j]=(M[i][j]+q*M[r][j])%P;} piv.push_back(c); r++; } M.resize(r); return r; }
Mt null(Mt M,int n){ V pv; elim(M,n,pv); vector<char> is(n,0); for(int p:pv) is[p]=1; Mt o; for(int f=0;f<n;f++) if(!is[f]){ V v(n,0); v[f]=1; for(size_t i=0;i<pv.size();i++) v[pv[i]]=(P-M[i][f])%P; o.push_back(v);} return o; }
int rk(Mt M){ if(M.empty()) return 0; V p; return elim(M,M[0].size(),p); }
V ap(const Mt&M,const V&e){ V o; for(auto&r:M){ long s=0; for(size_t j=0;j<e.size();j++) s+=r[j]*e[j]; o.push_back(s%P);} return o; }
int largest(const Mt&I,const Mt&A,const Mt&C,V*nodes=0){ int nz=I[0].size(), nw=I.size(); vector<Mt> Nc(P); for(int c=0;c<P;c++){ Mt M=C; for(int i=0;i<nw;i++) for(int j=0;j<nz;j++) M[i][j]=md(C[i][j]-(long)c*I[i][j]); Nc[c]=null(M,nz);} Mt S; bool go=true; if(nodes) nodes->clear();
  while(go){ go=false; for(int c=0;c<P&&!go;c++){ int d=Nc[c].size(), s=S.size(); if(!d) continue; Mt AB,IB; for(auto&b:Nc[c]){AB.push_back(ap(A,b)); IB.push_back(ap(I,b));} Mt E(nw,V(d+s)); for(int i=0;i<nw;i++){ for(int j=0;j<d;j++) E[i][j]=AB[j][i]; for(int j=0;j<s;j++) E[i][d+j]=S[j][i]; } Mt K=null(E,d+s);
      for(auto&x:K){ V w(nw,0); for(int j=0;j<d;j++) for(int i=0;i<nw;i++) w[i]=(w[i]+x[j]*IB[j][i])%P; Mt T=S; T.push_back(w); if(rk(T)==(int)T.size()){ S=T; go=true; if(nodes) nodes->push_back(c); break; } } } } return S.size(); }
int main(int ac,char**v){ P=atoi(v[1]); char mode=v[2][0]; int R=atoi(v[3]), B=atoi(v[4]); long n=atol(v[5]); rng.seed(atoi(v[6])); int rows=ac>7?atoi(v[7]):11, k=rows+2; for(int a=1;a<P;a++) for(int b=1;b<P;b++) if(a*b%P==1) iv[a]=b;
  map<int,long> h; int best=-1; V bn; int bb=0; V bl;
  for(long t=0;t<n;t++){ int be=B==-99?(rng()%3?(int)(rng()%4):rnd()):B; Mt I,A,C; V par;
    if(mode=='K'){ int M=rows-1-R, nz=rows, np=M+R; Mt Ip(np,V(nz,0)),Ap=Ip,Cp=Ip; for(int i=0;i<M;i++){ Ip[i][i]=1; Ap[i][i+1]=1; Cp[i][i]=1; Cp[i][i+1]=md(be-i);} for(int l=1;l<=R;l++){ int q=M+l-1; Ip[q][M+l]=1; if(l>1){ Ap[q][M+l-1]=1; Cp[q][M+l-1]=l; } }
      V l(np,0); int kind=rng()%8; if(kind==0) for(int&x:l) x=rnd(); else if(kind==1){ l[rng()%np]=1; l[rng()%np]=rnd(); } else { int ka=1+rng()%(P-1), ta=rng()%2?md(be-1):rnd(); if(M>0) l[M-1]=1; int g=rng()%4; for(int i=M-1;i>0;i--) l[i-1]=(i>g)?md((long)(ta-i)*l[i]%P*iv[ka]):rnd(); } for(int i=0;i<R;i++) if(kind) l[M+i]=rng()%2?rnd():0; if(R&&!l[M]) l[M]=1;
      par=l; Mt K=null(Mt(1,l),np); for(auto&x:K){ V a(nz,0),b=a,c=a; for(int i=0;i<np;i++) if(x[i]) for(int j=0;j<nz;j++){ a[j]=(a[j]+x[i]*Ip[i][j])%P; b[j]=(b[j]+x[i]*Ap[i][j])%P; c[j]=(c[j]+x[i]*Cp[i][j])%P; } I.push_back(a);A.push_back(b);C.push_back(c);} }
    else { int q=mode-'0', N=rows+1-R-q, u=R==2, nw=N-1+(q==2)+u, nz=nw+2; int iG=N-1, iep=N, iu=N+1, iz=N+1+u; if(nz!=rows){printf("dimension error %d\n",nz);return 1;} // order: g_0..g_(N-1), ep, (u_1), (ze)
      V nu(N-1); int c=rnd(), ka=1+rng()%(P-1), kind=rng()%6; int i0=rng()%3; for(int i=0;i<N-1;i++){ if(kind==0) nu[i]=rnd(); else if(i<i0) nu[i]=rng()%2?rnd():0; else { if(i==i0) nu[i]=ka; else { int den=md(k+1-be+i); nu[i]=den?md((long)(1-c)*nu[i-1]%P*iv[den]):rnd(); } } if(kind==1) nu[i]=0; } int mu=rng()%2?c:rnd(), m1=1+rng()%(P-1); par=nu; par.push_back(mu);
      auto add=[&](int a,vector<pair<int,int>> x,vector<pair<int,int>> y){ V i(nz,0),b=i,d=i; i[a]=1; for(auto&p:x) b[p.first]=md(b[p.first]+p.second); for(auto&p:y) d[p.first]=md(d[p.first]+p.second); I.push_back(i);A.push_back(b);C.push_back(d); };
      for(int i=0;i<N-1;i++) add(i,{{i+1,1},{iep,nu[i]}},{{i,1},{i+1,md(be-i)},{iep,md((long)(k+1)*nu[i])}}); (void)iG;
      if(q==2) add(iep,{{iz,1}},{{iep,mu},{iz,md(k)}}); if(u) add(iu,{{iep,m1}},{{iep,md((long)(k+1)*m1)}}); }
    V nd; int r=largest(I,A,C,&nd); h[r]++; if(r>best){best=r;bn=nd;bb=be;bl=par;} }
  printf("P=%d mode %c, parameter %d, rows %d, beta %s: largest rank of the entries on W %d of %d (7 of the last stages are not alpha for 11 rows); counts:",P,mode,R,rows,B==-99?"random":v[4],best,rows-2); for(auto&x:h) printf(" %d:%ld",x.first,x.second); printf("; best: beta=%d nodes",bb>P/2?bb-P:bb); for(int x:bn) printf(" %d",x); printf("\n"); }
