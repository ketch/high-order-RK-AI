// chains2b.cpp: exhaustive test of Lemma 6 and Lemma 5 of dirk/lower2 over F_P.   usage: chains2b P K type(0=O,1=N) mode(6|5)
// Unknown: rows r_1, r_2, ... given only by their moment sequences.  r_1 has the entries 1..K, r_i (i >= 2) the entries 1..K+1.
//   (r_iA)_j = y_(j+1), (r_iD)_j = (j+o) y_(j+1), o = 1 (type O) or 0 (type N, index shifted by one, the ORIGINAL D, not D+A), 1 <= j <= K.
// r_iA - ka r_i and r_iD - la r_i are combinations of r_1..r_(i-1).  All (ka,la), all solutions up to multiples of earlier rows; t is scaled so that
// (ka_2,la_2) is (0,0), (0,1) or (1,*).
// Conditions: sequences independent (mode 6: on 1..K; mode 5: on 1..K-1), no common eigenrow (E), equal neighboring nodes => coefficient 0 (DR).
// mode 6: are there chains of five rows for which r_1 vanishes on no interval of K-4 indices?   (Lemma 6: none)
// mode 5: here K stands for k+1 of Lemma 5 (r_1 = s_1 ends at the b-stage and has K = (dimension of T_k)+1 entries); also s_1A, s_1D not both multiples of s_1, and s_2, s_3, ... independent modulo s_1, s_1A, s_1D.  Chains of four rows?   (Lemma 5: none)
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
void extend(M&R,V&la){ // R[0] has K entries
  int i=R.size();cnt[i]++; if(window(R[0],K-4))win[i]++;else nowin[i]++;
  if(i==(mode==6?5:4))return;
  int n=K+1+2*i;
  for(int ka=0;ka<P;ka++)for(int l=0;l<P;l++){
    M A;for(int j=0;j<K;j++){V e(n,0),h(n,0);e[j+1]=1;e[j]=md(e[j]-ka);h[j+1]=md(j+1+o);h[j]=md(h[j]-l);for(int t=0;t<i;t++){e[K+1+t]=md(-R[t][j]);h[K+1+i+t]=md(-R[t][j]);}A.push_back(e);A.push_back(h);}
    M ker=kernel(A,n);
    // remove the span of the earlier rows r_2..r_(i): they are solutions too
    M old,cmp;for(int t=1;t<i;t++)old.push_back(V(R[t].begin(),R[t].end()));
    M cur=old;int r0=rk(cur,K+1);for(auto&v:ker){M c2=cur;c2.push_back(V(v.begin(),v.begin()+K+1));if(rk(c2,K+1)>r0){cur=c2;r0++;cmp.push_back(v);}}
    points(cmp,[&](const V&v){
      V y(v.begin(),v.begin()+K+1);
      if(l==la[i-1]&&v[K+1+i+i-1])return;                          // (DR), invariant under adding multiples of r_i
      M R2=R;R2.push_back(y);if(mode==6?!indep(R2,K):(!indep(R2,K-1)||!later(R2)))return;
      // (E): is y + (combination of r_2..r_(i)) a common eigenrow?  its sequence u satisfies u_(j+1) = ka u_j, (j+1..)u_(j+1) = la u_j
      M Q;for(int j=0;j<K;j++){V e(i,0),h(i,0);for(int t=0;t<i;t++){const V&u=t<i-1?R[t+1]:y;e[t]=md(u[j+1]-ka*u[j]);h[t]=md((long)(j+1+o)*u[j+1]-l*u[j]);}Q.push_back(e);Q.push_back(h);}
      for(auto&w:kernel(Q,i))if(w[i-1])return;
      V la2=la;la2.push_back(l);extend(R2,la2);});
  }
}
int main(int c,char**v){P=atoi(v[1]);K=atoi(v[2]);int N=atoi(v[3]);mode=atoi(v[4]);o=N?0:1; // below j runs from 0, so the factor is (j+1)+o
  if(P<=K+2){puts("P too small");return 1;}
  for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
  vector<pair<int,int>>st={{0,0},{0,1}};for(int l=0;l<P;l++)st.push_back({1,l});
  for(auto&s:st)for(int th=0;th<=P;th++){int ka=s.first,l=s.second; // th < P: r_2A = ka r_2 + r_1, r_2D = la r_2 + th r_1;  th = P: r_2A = ka r_2, r_2D = la r_2 + r_1
    M A;for(int j=0;j<K;j++){V e(K+1,0);if(th<P){e[j+1]=md(j+1+o-th);e[j]=md(e[j]-l+(long)th*ka);}else{e[j+1]=1;e[j]=md(-ka);}A.push_back(e);}
    points(kernel(A,K+1),[&](const V&y){V a(K);for(int j=0;j<K;j++)a[j]=th<P?md(y[j+1]-ka*y[j]):md((long)(j+1+o)*y[j+1]-l*y[j]);
      M R={a,y};if(!indep(R,mode==6?K:K-1))return;
      if(mode==5){ // s_1A and s_1D on 1..K-1
        M B1={V(a.begin(),a.begin()+K-1),V(a.begin()+1,a.end())},B2=B1;for(int j=0;j<K-1;j++)B2[1][j]=md((long)(j+1+o)*a[j+1]);
        if(rk(B1,K-1)<2&&rk(B2,K-1)<2)return; if(!later(R))return;}
      V la={-1,l};extend(R,la);});}
  printf("P = %d, K = %d, type %s, mode %d:",P,K,N?"N":"O",mode);for(int i=2;i<=5;i++)if(cnt[i])printf("  %d rows: %ld chains, %ld without window of length K-4;",i,cnt[i],nowin[i]);puts("");}
