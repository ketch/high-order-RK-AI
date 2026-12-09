// one_alpha.cpp: test of Lemma 5 of NOTES.md over F_P (type O), exhaustive.   usage: one_alpha P K MAXB
// Rows with exactly one a-stage (r_1) that act independently on T_k, given by their moment sequences; the enumeration of the sequences is taken from
// ../../checks/dirk_lower2b/chains2b.cpp.  New here: each later stage is an a "b-stage" or a "c-stage"; it can be a c-stage if y + (combination of r_2, ...)
// is orthogonal to F_(k+2): yA, yD without r_1-part, and one more moment exists.  At most MAXB b-stages.  D diagonal is used for all pairs of stages with equal nodes.
// Output: chains with 2..6 rows; with 5 rows: how many have all moments 2..K-4 equal to 0 ("special"), and the orders of the stages.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
using namespace std;
typedef vector<int> V; typedef vector<V> M;
int P,K,o,mode,inv_[64]; long cnt[8],win[8],nowin[8];
int md(long a){a%=P;return a<0?a+P:a;}
int rref(M&A,int n,vector<int>&pc){int r=0;pc.clear();for(int c=0;c<n&&r<(int)A.size();c++){int p=-1;for(int i=r;i<(int)A.size();i++)if(A[i][c]){p=i;break;}if(p<0)continue;swap(A[p],A[r]);int iv=inv_[A[r][c]];for(int j=c;j<n;j++)A[r][j]=A[r][j]*iv%P;for(int i=0;i<(int)A.size();i++)if(i!=r&&A[i][c]){int f=P-A[i][c];for(int j=c;j<n;j++)A[i][j]=(A[i][j]+f*A[r][j])%P;}pc.push_back(c);r++;}A.resize(r);return r;}
M kernel(M A,int n){vector<int>pc;rref(A,n,pc);M k;vector<char>is(n,0);for(int c:pc)is[c]=1;for(int f=0;f<n;f++)if(!is[f]){V v(n,0);v[f]=1;for(int i=0;i<(int)pc.size();i++)v[pc[i]]=md(-A[i][f]);k.push_back(v);}return k;}
int rk(M A,int n){vector<int>pc;return rref(A,n,pc);}
bool indep(const M&R,int L){M A;for(auto&r:R)A.push_back(V(r.begin(),r.begin()+L));return rk(A,L)==(int)R.size();}
// mode 5: s_1, s_1A, s_1D all lie in V_k and end at or before the last stage of s_1; the later rows end later, so on 1..K-1 they are independent modulo these three
bool later(const M&R){int L=K-1;const V&a=R[0];M B(3,V(L));for(int j=0;j<L;j++){B[0][j]=a[j];B[1][j]=a[j+1];B[2][j]=md((long)(j+1+o)*a[j+1]);}int r=rk(B,L);for(size_t t=1;t<R.size();t++)B.push_back(V(R[t].begin(),R[t].begin()+L));return rk(B,L)==r+(int)R.size()-1;}
bool window(const V&a,int L){int run=0;for(int j=0;j<K;j++){run=a[j]?0:run+1;if(run>=L)return true;}return false;}
// calls f on one representative of each point of the projective space of span(B)
template<class F> void points(const M&B,F f){int d=B.size();if(!d)return;vector<int>c(d,0);for(int l=0;l<d;l++){long N=1;for(int i=l+1;i<d;i++)N*=P;for(long q=0;q<N;q++){V v=B[l];long t=q;for(int i=l+1;i<d;i++){int x=t%P;t/=P;if(x)for(size_t j=0;j<v.size();j++)v[j]=(v[j]+x*B[i][j])%P;}f(v);}}}

#include <string>
int MAXB; map<string,long> pat[8]; long special[8],other[8],cimpl;
struct St{M R;M Dm;M Am;V la;string t;int nb;}; // Dm[t], Am[t]: coordinates of r_tD, r_tA (t>=1, index from 0) in r_1..r_t
void grow(const St&S){ int i=S.R.size(); cnt[i]++; pat[i][S.t]++; bool sp=true; for(auto&r:S.R)for(int j=1;j<=K-5;j++)if(r[j])sp=false; if(sp)special[i]++;else other[i]++;
  if(i==6)return; int n=K+1+2*i; const M&R=S.R;
  for(int ka=0;ka<P;ka++)for(int l=0;l<P;l++){
    M A;for(int j=0;j<K;j++){V e(n,0),h(n,0);e[j+1]=1;e[j]=md(e[j]-ka);h[j+1]=md(j+1+o);h[j]=md(h[j]-l);for(int t=0;t<i;t++){e[K+1+t]=md(-R[t][j]);h[K+1+i+t]=md(-R[t][j]);}A.push_back(e);A.push_back(h);}
    M ker=kernel(A,n); M cur,cmp;for(int t=1;t<i;t++)cur.push_back(R[t]);int r0=rk(cur,K+1);
    for(auto&v:ker){M c2=cur;c2.push_back(V(v.begin(),v.begin()+K+1));if(rk(c2,K+1)>r0){cur=c2;r0++;cmp.push_back(v);}}
    points(cmp,[&](const V&v){ V y(v.begin(),v.begin()+K+1); M R2=R;R2.push_back(y);if(!indep(R2,K))return;
      M Q;for(int j=0;j<K;j++){V e(i,0),h(i,0);for(int t=0;t<i;t++){const V&u=t<i-1?R[t+1]:y;e[t]=md(u[j+1]-ka*u[j]);h[t]=md((long)(j+1+o)*u[j+1]-l*u[j]);}Q.push_back(e);Q.push_back(h);}
      for(auto&w:kernel(Q,i))if(w[i-1])return;                      // (E)
      V dy(i+1),ay(i+1);for(int t=0;t<i;t++){ay[t]=v[K+1+t];dy[t]=v[K+1+i+t];}ay[i]=ka;dy[i]=l;
      St N=S;N.R=R2;N.Dm.push_back(dy);N.Am.push_back(ay);N.la.push_back(l);
      // u = y + sum_(t>=1) w_t r_t, u(D-l) must be 0 at all stages j < i with node l
      for(int j=i-1;j>=1;j--)if(N.la[j]==l){ M B; // unknown w_1..w_(i-1) and factor of y; equations: coordinates > j of u(D-l) are 0
        for(int q=j+1;q<i;q++){V e(i,0);for(int t=1;t<=i;t++){int x=q<=t?N.Dm[t][q]:0;if(q==t)x=md(x-l);e[t-1]=x;}B.push_back(e);}
        M kk;if(B.empty()){for(int t=0;t<i;t++){V e(i,0);e[t]=1;kk.push_back(e);}}else kk=kernel(B,i);
        for(auto&w:kk){long x=0;for(int t=1;t<=i;t++)if(j<=t)x+=(long)w[t-1]*md(N.Dm[t][j]-(j==t?l:0));if(x%P)return;} }
      // c-stage?  u = y + sum w_t r_t with uA, uD without r_1-part and (K+2)(uA)_(K+1) = (uD)_(K+1)
      M C(3,V(i,0));for(int t=1;t<=i;t++){C[0][t-1]=N.Am[t][0];C[1][t-1]=N.Dm[t][0];}
      // third condition on the solutions of the first two: value of uA, uD at index K+1 as combination of r_2.. (the r_1-parts cancel)
      for(int t=1;t<=i;t++){long x=0;for(int q=1;q<=t;q++)x+=(long)md(N.Dm[t][q]-(long)(K+1+o)*N.Am[t][q])*N.R[q][K];C[2][t-1]=md(x);}
      bool c=false;for(auto&w:kernel(C,i))if(w[i-1])c=true;
      if(c&&ka)cimpl++;
      if(!c){N.nb++;if(N.nb>MAXB)return;} N.t+=c?'c':'b'; grow(N);});}
}
int main(int c,char**v){P=atoi(v[1]);K=atoi(v[2]);MAXB=atoi(v[3]);mode=6;o=1;
  if(P<=K+3){puts("P too small");return 1;}
  for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
  vector<pair<int,int>>st={{0,0},{0,1}};for(int l=0;l<P;l++)st.push_back({1,l});
  for(auto&s:st)for(int th=0;th<=P;th++){int ka=s.first,l=s.second;
    M A;for(int j=0;j<K;j++){V e(K+1,0);if(th<P){e[j+1]=md(j+1+o-th);e[j]=md(e[j]-l+(long)th*ka);}else{e[j+1]=1;e[j]=md(-ka);}A.push_back(e);}
    points(kernel(A,K+1),[&](const V&y){V a(K);for(int j=0;j<K;j++)a[j]=th<P?md(y[j+1]-ka*y[j]):md((long)(j+1+o)*y[j+1]-l*y[j]);
      M R={a,y};if(!indep(R,K))return; St S;S.R=R;S.la={-1,l};S.Dm={V(1,0),V{th<P?th:1,l}};S.Am={V(1,0),V{th<P?1:0,ka}};S.t="ab";S.nb=1;grow(S);});}
  printf("P = %d, K = %d, at most %d b-stages; c-stages with a != 0: %ld\n",P,K,MAXB,cimpl);
  for(int i=2;i<=6;i++){printf(" %d rows: %ld chains, all moments 2..K-4 zero: %ld, others: %ld;",i,cnt[i],special[i],other[i]);for(auto&x:pat[i])printf(" %s:%ld",x.first.c_str(),x.second);puts("");}}
