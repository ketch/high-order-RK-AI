// rows7.cpp P TYPES DROP NBASE SEED    Test of Lemma 6 of NOTES.md (at most seven rows while no row acts as 0), modulo a small prime P. Only these facts are imposed:
// stages of type a (order k), b (order k+1), r (order >= k+2); R_k = all rows on these stages; one row of R_(k+1) ends at each b and r, one of R_(k+2) at each r;
// A strictly lowers the last stage and maps R_(k+1) to R_k, R_(k+2) to R_(k+1); C is diagonal, R_(k+2)C in R_(k+1); A is injective on R_(k+1); fCA = fAC+fA^2 for f in R_(k+2).
// TYPES, e.g. aabbrrrr. DROP: n nothing, Z the last identity, I injectivity. NBASE random choices of the part before the first r after the last a or b.
// Output: for each length, how many different extensions were reached (capped search: all extensions of each base are enumerated).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <random>
#include <string>
using namespace std; int P; string ty; char drop; typedef vector<int> V; int n; int inv_[16]; int c[12]; struct Row{int r[12];int a[12];}; vector<Row> R; // R: basis of R_(k+1), one per non-a stage, with images under A
vector<int> en; long cnt[14]; mt19937 g; long budget;
static void comb(const int*x,int m,int*r,int*a){memset(r,0,48);memset(a,0,48);for(int i=0;i<m;i++)if(x[i])for(int j=0;j<n;j++){r[j]=(r[j]+x[i]*R[i].r[j])%P;a[j]=(a[j]+x[i]*R[i].a[j])%P;}}
static bool inj(){vector<V>M;for(auto&r:R)M.push_back(V(r.a,r.a+n));int rk=0;for(int col=0;col<n;col++){size_t i=rk;while(i<M.size()&&!M[i][col])i++;if(i==M.size())continue;swap(M[i],M[rk]);for(size_t j=rk+1;j<M.size();j++)if(M[j][col]){int f=M[j][col]*inv_[M[rk][col]]%P;for(int q=0;q<n;q++)M[j][q]=(M[j][q]+(P-f)*M[rk][q])%P;}rk++;}return rk==(int)M.size();}
struct Co{int r[12],a[12];};
static void ext(int s){cnt[s]++;if(s==n||budget--<0)return;
 int m=R.size();if(ty[s]!='r')return;long N=1;for(int i=0;i<m;i++)N*=P;vector<Co>T(N),Z;
 for(long u=0;u<N;u++){int x[12];long q=u;for(int i=0;i<m;i++){x[i]=q%P;q/=P;}comb(x,m,T[u].r,T[u].a);bool z=true;for(int j=0;j<s;j++)if(ty[j]=='r'&&T[u].r[j])z=false;if(z)Z.push_back(T[u]);}
 // the new row f is normalized: its entries at earlier stages r are 0 (subtract rows of R_(k+2)); so f(C-c) = sv is 0 there too
 for(int nd=0;nd<P;nd++)for(auto&l:T){int t[12];if(drop!='Z')for(int j=0;j<n;j++)t[j]=((l.r[j]*c[j]+l.a[j]-nd*l.r[j])%P+P)%P;
  for(auto&sv:Z){bool ok=true;if(drop!='Z')for(int j=0;j<n&&ok;j++)if(sv.a[j]!=t[j])ok=false;for(int j=0;j<s&&ok;j++)if(c[j]==nd&&sv.r[j])ok=false;if(!ok)continue;
   c[s]=nd;vector<int>fr;Row f;memset(&f,0,sizeof f);for(int j=0;j<s;j++){if(ty[j]=='r')continue;if(c[j]==nd)fr.push_back(j);else f.r[j]=sv.r[j]*inv_[(c[j]-nd+P)%P]%P;}f.r[s]=1;memcpy(f.a,l.r,48);
   long K=1,q;for(size_t i=0;i<fr.size();i++)K*=P;for(long h=0;h<K;h++){q=h;for(int j:fr){f.r[j]=q%P;q/=P;}R.push_back(f);en.push_back(s);if(drop=='I'||inj())ext(s+1);R.pop_back();en.pop_back();if(budget<0)return;}}}}
int main(int ac,char**av){P=atoi(av[1]);ty=av[2];drop=av[3][0];long NB=atol(av[4]);g.seed(atoi(av[5]));n=ty.size();for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
 int s0=0;for(int i=0;i<n;i++)if(ty[i]!='r')s0=i+1;long bases=0,cut=0;
 for(long t=0;t<NB;t++){R.clear();en.clear();bool ok=true;for(int i=0;i<s0;i++)c[i]=g()%P;
  for(int s=0;s<s0&&ok;s++){if(ty[s]=='a')continue;if(ty[s]=='b'){Row f;memset(&f,0,sizeof f);for(int j=0;j<s;j++){f.r[j]=g()%P;f.a[j]=g()%P;}f.r[s]=1;R.push_back(f);en.push_back(s);ok=inj();}
   else{ // r before the last b: rho A = g1, rho C = xi rho, g1C = xi g1 - g1A is what the proof derives; here it is searched at random
    int m=R.size();bool found=false;for(int tr=0;tr<200&&!found;tr++){int x[12],y[12];for(int i=0;i<m;i++){x[i]=g()%P;y[i]=g()%P;}int l[12],la[12],sv[12],sa[12];comb(x,m,l,la);comb(y,m,sv,sa);int nd=c[s];bool o=true;for(int j=0;j<s;j++)if(c[j]==nd&&sv[j])o=false;for(int j=0;j<n&&o;j++)if((nd*l[j]+sa[j]-l[j]*c[j]%P-la[j]+2*P)%P)o=false;if(!o)continue;
     Row f;memset(&f,0,sizeof f);for(int j=0;j<s;j++)f.r[j]=c[j]==nd?g()%P:sv[j]*inv_[(c[j]-nd+P)%P]%P;f.r[s]=1;memcpy(f.a,l,48);R.push_back(f);en.push_back(s);if(inj())found=true;else{R.pop_back();en.pop_back();}}
    ok=found;}}
  if(!ok)continue;bases++;budget=3000;ext(s0);if(budget<0)cut++;}
 printf("P=%d %s drop=%c random choices %ld, bases %ld (cut off: %ld); reached",P,ty.c_str(),drop,NB,bases,cut);for(int s=s0;s<=n;s++)printf("  %d rows: %ld",s,cnt[s]);puts("");}
