// eighth_row.cpp P MODE SAMPLES SEED   (own program of the check; does not use rows7.cpp)
// Abstract model of the rows before the first row that acts as 0. A row of R_k(s) is determined by its entries at the N stages that are not
// pivots of F_k, so R_k(s) = K^N and C is the diagonal matrix of the nodes. R1 = R_(k+1), R2 = R_(k+2) are subspaces, A: R1 -> K^N lowers the
// last stage, R2 A and R2 C are in R1, and fCA = fAC + fA^2 for f in R2 (Q6).
// A new stage rho with node c: f = (phi,1), phi(C-c) = s in R1, a = fA in R1, c a + sA = aC + aA. For fixed c this is LINEAR in (phi,a).
// Trivial solutions: (f0 + phi0, f0 A) with f0 in R2 and phi0(C-c) = 0; then f-f0 = (phi0,1) has (f-f0)A = 0, (f-f0)C = c(f-f0), excluded by (F2).
// They form a space of dimension dim R2 + #{j: c_j = c}. The stage is possible iff there are more solutions.
// Only (Q6) and (F2) are used for the last stage, and injectivity of A only on the rows BEFORE it: this is the situation X(s-1) = 0.
// MODE 0: base without rho (e0 = 0), from the normal form (4.1), x = 0, x' = 1 (C may be shifted and scaled), beta stages e < e'.
// MODE 1: base alpha, beta g, rho, alpha, beta h in the admissible sequences (e0 = 1), rho C = 0 after a shift of C.
// Output: largest number of rows reached with A injective on R1, and the number of states with m rows that admit one more rho in the weak sense.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <random>
using namespace std; typedef vector<int> V; typedef vector<V> M; int P; int inv_[1000]; mt19937 rg;
int md(long a){a%=P;return a<0?a+P:a;} int rnd(){return rg()%P;}
int reduce(M&A,vector<int>&pv){int r=0,n=A.empty()?0:A[0].size();pv.clear();for(int c=0;c<n&&r<(int)A.size();c++){int i=r;while(i<(int)A.size()&&!A[i][c])i++;if(i==(int)A.size())continue;swap(A[i],A[r]);int f=inv_[A[r][c]];for(int&y:A[r])y=y*f%P;for(int j=0;j<(int)A.size();j++)if(j!=r&&A[j][c]){int g=P-A[j][c];for(int q=0;q<n;q++)A[j][q]=(A[j][q]+g*A[r][q])%P;}pv.push_back(c);r++;}A.resize(r);return r;}
int rk(M A){vector<int>p;return A.empty()?0:reduce(A,p);}
M kernel(M A,int n){vector<int>pv;if(!A.empty())reduce(A,pv);vector<char>ip(n,0);for(int c:pv)ip[c]=1;M K;for(int c=0;c<n;c++)if(!ip[c]){V u(n,0);u[c]=1;for(size_t i=0;i<pv.size();i++)u[pv[i]]=md(-A[i][c]);K.push_back(u);}return K;}
struct St{int N;V c;M R1,R1A;vector<char>in2;};   // R1: basis rows, R1A: images under A, in2: basis row is in R2
// solutions (phi, sigma, alpha): phi(C-c) = sum sigma_i R1_i, a = sum alpha_i R1_i; equations in K^N
M sol(const St&S,int c){int N=S.N,m=S.R1.size(),n=N+2*m;M E;for(int j=0;j<N;j++){V e(n,0);e[j]=md(S.c[j]-c);for(int i=0;i<m;i++)e[N+i]=md(-S.R1[i][j]);E.push_back(e);V f(n,0);for(int i=0;i<m;i++){f[N+i]=S.R1A[i][j];f[N+m+i]=md((long)(c-S.c[j])*S.R1[i][j]-S.R1A[i][j]);}E.push_back(f);}return kernel(E,n);}
int nR2(const St&S){int r=0;for(char b:S.in2)r+=b;return r;}
St add(const St&S,int c,const V&w){St T=S;int N=S.N,m=S.R1.size();for(auto&r:T.R1)r.push_back(0);for(auto&r:T.R1A)r.push_back(0);T.c.push_back(c);T.N++;V f(w.begin(),w.begin()+N);f.push_back(1);V a(N+1,0);for(int i=0;i<m;i++)for(int j=0;j<N;j++)a[j]=(a[j]+w[N+m+i]*S.R1[i][j])%P;T.R1.push_back(f);T.R1A.push_back(a);T.in2.push_back(1);return T;}
map<int,long> weak,seen;int best=0;
void grow(const St&S){seen[S.N]++;if(S.N>best)best=S.N;int r2=nR2(S);vector<pair<int,V>>opt;bool w=false;for(int c=0;c<P;c++){M K=sol(S,c);int x=(int)K.size();for(int d:S.c)if(d==c)x--;if(x<r2){puts("bug");exit(1);}if(x==r2)continue;w=true;for(int tr=0;tr<3;tr++){V v(K[0].size(),0);for(auto&k:K){int q=rnd();for(size_t i=0;i<v.size();i++)v[i]=(v[i]+q*k[i])%P;}St T=add(S,c,v);if(rk(T.R1A)==(int)T.R1A.size())opt.push_back({c,v});}}
 if(w)weak[S.N]++;if(opt.empty()||S.N>=9)return;size_t lim=opt.size()<4?opt.size():4;for(size_t i=0;i<lim;i++){auto&o=opt[rg()%opt.size()];grow(add(S,o.first,o.second));}}
int main(int ac,char**av){P=atoi(av[1]);int mode=atoi(av[2]);long ns=atol(av[3]);rg.seed(atoi(av[4]));for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;long bases=0;
 for(long it=0;it<ns;it++){St S;
  if(mode==0){int ty=rg()%3,e=ty==0?2:1,ep=ty==2?2:3;S.N=4;S.c=V(4);for(int&y:S.c)y=rnd();S.c[ep]=1;int be=1+rg()%(P-1),v=rnd();if(rg()%4==0)v=md(-2*inv_[be]);V l(4,0),lp(4,0);for(int j=0;j<e;j++)l[j]=rnd();l[e]=1;for(int j=0;j<ep;j++)lp[j]=rnd();lp[ep]=1;
   for(int j=e;j<ep;j++)if(S.c[j]!=1)lp[j]=md((long)l[j]*S.c[j]%P*inv_[md((long)be*(S.c[j]-1))]);
   V p(4),q(4);int den=md(2+be*v);bool ok=true;for(int j=0;j<4;j++){int num=md((long)be*lp[j]%P*(S.c[j]-1)-(long)l[j]*S.c[j]);if(den)p[j]=num*inv_[den]%P;else{if(num){if(j<e&&S.c[j]!=0){l[j]=md((long)be*lp[j]%P*(S.c[j]-1)%P*inv_[S.c[j]]);}else ok=false;}p[j]=j<e?rnd():0;}if(j>=e&&p[j])ok=false;q[j]=md((long)v*p[j]-(long)lp[j]*(S.c[j]-1));if(j>=ep&&q[j])ok=false;}if(!ok)continue;S.R1={l,lp};S.R1A={p,q};S.in2={0,0};}
  else{int pos[4][4]={{0,0,1,2},{0,1,0,2},{0,1,2,0},{0,0,1,2}};int*ty=pos[rg()%3];S.N=5;S.c=V(5);for(int&y:S.c)y=rnd();V g(5,0),r(5,0),h(5,0),gA(5),rA,hA(5,0);int eg=0,er=0;for(int j=0;j<4;j++){if(ty[j]==1)eg=j;if(ty[j]==2)er=j;}S.c[eg]=S.c[er]=0;for(int j=0;j<eg;j++)g[j]=rnd();g[eg]=1;for(int j=0;j<er;j++)r[j]=S.c[j]?0:rnd();r[er]=1;for(int j=0;j<5;j++)gA[j]=md(-(long)g[j]*S.c[j]);rA=g;for(int j=0;j<4;j++)h[j]=rnd(),hA[j]=rnd();h[4]=1;if(rg()%3==0)hA=r;S.R1={g,r,h};S.R1A={gA,rA,hA};S.in2={0,1,0};}
  if(rk(S.R1A)<(int)S.R1A.size())continue;bases++;grow(S);}
 printf("P=%d mode=%d samples=%ld bases=%ld  largest number of rows with A injective: %d\n",P,mode,ns,bases,best);for(auto&s:seen)printf("  rows %d: states %ld, of these admit one more rho (only X(s-1) = 0 used): %ld\n",s.first,s.second,weak[s.first]);}
