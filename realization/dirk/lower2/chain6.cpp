// chain6.cpp P K NT: exhaustive test over F_P of Lemma 6 of NOTES.md (P prime, P >= K+5: otherwise j+3 = 0 mod P occurs and the chains of integrals at one node are missed).  [M]
// Rows r_1 (one a-stage) and r_2, r_3, ... in V_(k+1), with moments nu_j, 1 <= j <= K (r_1) or K+1 (the others), independent on 1 <= j <= K (X = 0):
//   r_i A = ka_i r_i + sum al r_l,  r_i D' = la_i r_i + sum be r_l (l < i),  nu_(j+1)(r) = nu_j(rA),  (j+1) nu_(j+1)(r) = nu_j(rD'), 1 <= j <= K.
// (DR): equal nodes at neighbors i, i-1 => the coefficient of r_(i-1) in r_i D is 0.  Type O: D = D'; type N: D = D'-A.   (E): no row with rA = ka r, rD' = la r.
// Claim: if r_3 exists in a chain with five rows, then r_1 is 0 on a window of at least K-4 consecutive moments.   MAXROW rows are tried.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
using namespace std; typedef vector<int> V; int P,K,NT,INV[300]; inline int md(long a){a%=P;return a<0?a+P:a;}
vector<V> nullsp(vector<V> A,int n){ int r=0; vector<int> piv; int m=A.size();
  for(int c=0;c<n&&r<m;c++){int i=r;while(i<m&&!A[i][c])i++; if(i==m)continue; swap(A[i],A[r]); int iv=INV[A[r][c]]; for(int k=0;k<n;k++)A[r][k]=A[r][k]*iv%P;
    for(int t=0;t<m;t++)if(t!=r&&A[t][c]){int f=P-A[t][c];for(int k=0;k<n;k++)A[t][k]=(A[t][k]+f*A[r][k])%P;} piv.push_back(c);r++;}
  vector<char> isp(n,0);for(int c:piv)isp[c]=1; vector<V> out; for(int f=0;f<n;f++)if(!isp[f]){V x(n,0);x[f]=1;for(int i=0;i<r;i++)x[piv[i]]=md(-A[i][f]);out.push_back(x);} return out;}
int rankK(const vector<V>&R){ vector<V> M; for(auto&r:R)M.push_back(V(r.begin()+1,r.begin()+K+1)); return K-(int)nullsp(M,K).size(); }
struct Ch{ vector<V> m; V ka,la; vector<V> al,be; };   // al[i], be[i]: coefficients with respect to the earlier rows
long cnt[10],bad=0,win=0; map<string,long> st; int MAXR=5;
int window(const V&a){int b=0,c=0;for(int j=1;j<=K;j++){if(a[j])c=0;else c++;if(c>b)b=c;}return b;}
void ext(const Ch&c){ int L=c.m.size(); cnt[L]++; 
  if(L==MAXR){ int w=window(c.m[0]); if(w<K-4){bad++; if(bad<5){printf("counterexample r_1:");for(int j=1;j<=K;j++)printf(" %d",c.m[0][j]);printf("\n");}} else win++; return; }
  for(int ka=0;ka<P;ka++)for(int la=0;la<P;la++){ int n=K+1+2*L; // unknown nu_1..nu_(K+1), al, be
    vector<V> S; for(int j=1;j<=K;j++){V a(n,0),b(n,0); a[j]=1; a[j-1]=md(-ka); b[j]=md(j+1); b[j-1]=md(-la); for(int l=0;l<L;l++){a[K+1+l]=md(-c.m[l][j]); b[K+1+L+l]=md(-c.m[l][j]);} S.push_back(a);S.push_back(b);}
    int nd=NT?md(la-ka):la, np=NT?md(c.la[L-1]-c.ka[L-1]):c.la[L-1];
    if(nd==np){V a(n,0); a[K+1+L+L-1]=1; if(NT)a[K+1+L-1]=P-1; S.push_back(a);}
    auto B=nullsp(S,n); if(B.empty())continue;
    // remove earlier rows of V_(k+1): they change al, be; normalize: the solution must be independent of the earlier rows on 1..K
    { // representatives modulo the earlier rows r_2..r_L, which are solutions themselves
      map<int,V> E; auto add=[&](V x){ for(int q=0;q<n;q++)if(x[q]){ auto it=E.find(q); if(it==E.end()){int iv=INV[x[q]];for(auto&t:x)t=t*iv%P;E[q]=x;return true;} int f=P-x[q];for(int z=q;z<n;z++)x[z]=(x[z]+f*it->second[z])%P; } return false; };
      for(int l=1;l<L;l++){ V x(n,0); for(int j=1;j<=K+1;j++)x[j-1]=c.m[l][j]; for(int z=0;z<l;z++){x[K+1+z]=c.al[l][z];x[K+1+L+z]=c.be[l][z];} x[K+1+l]=md(c.ka[l]-ka); x[K+1+L+l]=md(c.la[l]-la); add(x); }
      vector<V> C; for(auto&x:B)if(add(x))C.push_back(x); B=C; if(B.empty())continue; }
    int d=B.size(); if(d>4){printf("dimension %d\n",d);exit(1);} long tot=1;for(int i=0;i<d;i++)tot*=P;
    // only one representative modulo scaling: first nonzero coefficient 1
    vector<V> got; for(int lead=0;lead<d;lead++){ long t2=1;for(int i=lead+1;i<d;i++)t2*=P; for(long t=0;t<t2;t++){ V x=B[lead]; long u=t; for(int i=lead+1;i<d;i++){int f=u%P;u/=P; if(f)for(int q=0;q<n;q++)x[q]=(x[q]+f*B[i][q])%P;}
        bool eig=true; for(int q=K+1;q<n;q++)if(x[q])eig=false; if(eig)continue;
        Ch e=c; V m(K+2,0); for(int j=1;j<=K+1;j++)m[j]=x[j-1]; e.m.push_back(m); if(rankK(e.m)<L+1)continue; 
        // (E) also for r + combination of earlier rows: skipped here (this can only add chains)
        e.ka.push_back(ka); e.la.push_back(la); e.al.push_back(V(x.begin()+K+1,x.begin()+K+1+L)); e.be.push_back(V(x.begin()+K+1+L,x.end())); ext(e); if(bad>20)return; } } } }
int main(int ac,char**av){ P=atoi(av[1]);K=atoi(av[2]);NT=atoi(av[3]); if(ac>4)MAXR=atoi(av[4]); for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)INV[a]=b;
  // r_2: al = 1 (r_1 = r_2A-ka r_2) or al = 0, th = 1 (r_1 = r_2D'-la r_2); all ka, la, th
  for(int al=0;al<2;al++)for(int ka=0;ka<P;ka++)for(int la=0;la<P;la++)for(int th=al?0:1;th<(al?P:2);th++){ if(!((ka==0&&la<=1)||ka==1))continue;   // scaling of t
    vector<V> S; for(int j=1;j<=K;j++){V e(K+1,0); if(al){e[j]=md(j+1-th); e[j-1]=md(-la+(long)th*ka);} else {e[j]=1;e[j-1]=md(-ka);} S.push_back(e);} auto B=nullsp(S,K+1); int d=B.size(); if(!d)continue;
    for(int lead=0;lead<d;lead++){ long t2=1;for(int i=lead+1;i<d;i++)t2*=P; for(long t=0;t<t2;t++){ V x=B[lead]; long u=t; for(int i=lead+1;i<d;i++){int f=u%P;u/=P; if(f)for(int q=0;q<=K;q++)x[q]=(x[q]+f*B[i][q])%P;}
      Ch c; V a(K+2,0),y(K+2,0); for(int j=1;j<=K+1;j++)y[j]=x[j-1]; for(int j=1;j<=K;j++)a[j]=al?md(y[j+1]-(long)ka*y[j]):md((long)(j+1)*y[j+1]-(long)la*y[j]); c.m={a,y}; if(rankK(c.m)<2)continue;
      // ka_1, la_1 are free: r_2 and r_1 equal nodes only matters for r_2 (coefficient th or th-al): always allowed here
      c.ka={0,ka}; c.la={0,la}; c.al={V(),V(1,al)}; c.be={V(),V(1,al?th:1)}; ext(c); if(bad>20)break; } } }
  printf("P=%d K=%d type %s: chains with 2,3,4,5 rows: %ld %ld %ld %ld; with %d rows and a window of length >= K-4: %ld, without (counterexamples): %ld\n",P,K,NT?"N":"O",cnt[2],cnt[3],cnt[4],cnt[5],MAXR,win,bad); }
