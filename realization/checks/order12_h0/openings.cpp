// Exhaustive (or sampled) test of Proposition 3 and of the by-product dim F_7 >= 8, from the definition of F_k, over the field with P elements.
// Written for the check; shares no code with ../../order12.   Build: c++ -O3 -std=c++17 -o openings openings.cpp
// Usage: ./openings P L0 d2 d3 d4 d5 d6 keep seed [c3]     (c3: run only this value of the second node)   keep = probability of exploring a branch at each of stages 4..7 (1 = exhaustive)
//
// Columns are restricted to the stages 2,3,...; there a column w eta with |w|>=1 depends only on a_mj (j>=2), c_m and zeta = C eta.
// Given the earlier stages and the node c_m, all entries at stage m are LINEAR in (a_m, zeta_m).  If F_k (dimension d_k) is determined by its
// entries at the first d_k of these stages (Lemma 1, "Prefix"), the condition on a later stage m is linear as well.  So all openings are found by
// running through all nodes c_m in F_P and all points of P(Sol/Red), where Red = span of the earlier rows with the same node (redundant stages).
// Normalization: node of the first of these stages = 1 (scaling of t), stage vectors up to scale, modulo Red (row operations that commute with C).
// Openings in which two adjacent moments of u (type A: also of u_3) vanish are counted and discarded: by Step 1 of "Opening" and the first statement
// of Lemma 2 they cannot be continued to a tableau.  That statement was checked by hand; it uses "Visible", which is not a property of the first stages.
// L0 = 1: base vector C eta, polynomial t (Proposition 3).   L0 = 0: the base vector z itself, polynomial 1, no relation Az = Dz, and
// "no end column" (no row with rA = 0, rD = 0): the transposed situation of the last lemma of short_proofs.tex; then d2.. are dim F_1, F_2,...
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <random>
#include <cassert>
using namespace std; typedef int I; typedef vector<I> V; typedef vector<V> M;
static I P,L0; static I inv_[2000]; static double keep=1; static int c3=-1; static mt19937 rng;
static int d[8];                       // d[l] = dim at level l=1..5 (degree l+L0), d[6] = 7 for the test of the by-product
static int nw[8]; static vector<array<I,3>> W[8];   // W[l]: (letter, parent index in W[l-1], coefficient of the polynomial)
static I A[12][12],c[12],ze[12]; static vector<I> col[12][8];   // col[m][l][w] = entry at stage m of word w of level l
static long long cnt[12],surv=0,bad=0,ninth=0,ninthtried=0;
static int rref(M&m,int nc,vector<int>&pv){int r=0;pv.clear();for(int j=0;j<nc&&r<(int)m.size();j++){int i=r;while(i<(int)m.size()&&!m[i][j])i++;if(i==(int)m.size())continue;swap(m[i],m[r]);
  I iv=inv_[m[r][j]];for(auto&x:m[r])x=x*iv%P;for(i=0;i<(int)m.size();i++)if(i!=r&&m[i][j]){I f=P-m[i][j];for(int k=j;k<(int)m[i].size();k++)m[i][k]=(m[i][k]+f*m[r][k])%P;}pv.push_back(j);r++;}m.resize(r);return r;}
static int rankF(int l,int n){ // rank of F (levels 1..l) on stages 0..n-1
  M m;for(int q=1;q<=l;q++)for(int w=0;w<nw[q]-1;w++){V r(n);for(int s=0;s<n;s++)r[s]=(col[s][q][w]+(P-W[q][w][2])*col[s][q][nw[q]-1])%P;m.push_back(r);}
  vector<int>pv;return rref(m,n,pv);}
// solution space for (a_m0..a_m,m-1, zeta) for node cm with constraints at levels l with d[l] < m+1, l<=lmax
static M sol(int m,I cm,int lmax,M*lam=nullptr){
  int nu=m+1; vector<int> off(8,-1); int tot=nu; for(int l=1;l<=lmax;l++)if(d[l]<=m&&l>1){off[l]=tot;tot+=d[l];}
  // entries of words at stage m as linear forms
  vector<M> E(lmax+1); E[0]=M(1,V(nu,0)); E[0][0][m]=1;
  for(int l=1;l<=lmax;l++){E[l]=M(nw[l],V(nu,0));for(int w=0;w<nw[l];w++){auto&q=W[l][w];if(q[0]==0)for(int s=0;s<m;s++)E[l][w][s]=col[s][l-1][q[1]];else for(int s=0;s<nu;s++)E[l][w][s]=cm*E[l-1][q[1]][s]%P;}}
  M eq; if(L0==1&&cm==0){V r(tot,0);r[m]=1;eq.push_back(r);}
  for(int l=2;l<=lmax;l++)if(off[l]>=0)for(int q=1;q<=l;q++)for(int w=0;w<nw[q]-1;w++){V r(tot,0);I f=P-W[q][w][2];int pw=nw[q]-1;
     for(int s=0;s<nu;s++)r[s]=(E[q][w][s]+f*E[q][pw][s])%P; for(int s=0;s<d[l];s++)r[off[l]+s]=(P-(col[s][q][w]+f*col[s][q][pw])%P)%P; eq.push_back(r);}
  vector<int>pv;rref(eq,tot,pv);vector<char>is(tot,0);for(int x:pv)is[x]=1;M out;
  for(int f=0;f<tot;f++)if(!is[f]){V v(tot,0);v[f]=1;for(size_t i=0;i<pv.size();i++)v[pv[i]]=(P-eq[i][f])%P;out.push_back(v);}
  // order: unknown lambda determined by (a,zeta) (rank d_l on the first d_l stages), so projection to the first nu coordinates is injective
  if(lam)*lam=out; return out;}
static M complement(int m,I cm,const M&S,int*red=nullptr){ // basis of Sol modulo Red
  int nu=m+1;M R;for(int i=0;i<m;i++)if(c[i]==cm){V r(nu,0);for(int j=0;j<i;j++)r[j]=A[i][j];r[m]=ze[i];R.push_back(r);} if(L0==0&&cm==0){V r(nu,0);r[m]=1;R.push_back(r);}
  vector<int>pv;int r0=R.empty()?0:rref(R,nu,pv);M out;
  for(auto&s:S){M T=R;T.push_back(V(s.begin(),s.begin()+nu));if(rref(T,nu,pv)>(int)R.size()){R=T;out.push_back(s);}} if(red)*red=r0; 
  if((int)out.size()+r0!=(int)S.size()&&!(L0==0&&cm==0)){printf("Red not inside Sol?\n");exit(1);} return out;}
static void setstage(int m,I cm,const V&v,int lmax){c[m]=cm;for(int j=0;j<m;j++)A[m][j]=v[j];ze[m]=v[m];col[m][0]=V(1,ze[m]);
  for(int l=1;l<=lmax;l++){col[m][l].assign(nw[l],0);for(int w=0;w<nw[l];w++){auto&q=W[l][w];I x=0;if(q[0]==0){for(int s=0;s<m;s++)x=(x+A[m][s]*col[s][l-1][q[1]])%P;}else x=cm*col[m][l-1][q[1]]%P;col[m][l][w]=x;}}}
static void check8(){ // stages 0..6 = 2..8 complete: V = e_8 - sum lambda e_i orthogonal to F at level 5
  surv++; M m;for(int q=1;q<=5;q++)for(int w=0;w<nw[q]-1;w++){V r(7);for(int s=0;s<7;s++)r[s]=(col[s][q][w]+(P-W[q][w][2])*col[s][q][nw[q]-1])%P;m.push_back(r);}
  vector<int>pv;int r=rref(m,7,pv);bool ok=(r==6&&pv[5]==5);V v(7,0);v[6]=1;if(ok)for(int i=0;i<6;i++)v[i]=(P-m[i][6])%P;
  I x=c[6];V mo(6,0);for(int k=0;k<6;k++)for(int s=0;s<7;s++)mo[k]=(mo[k]+v[s]*col[s][k][nw[k]-1])%P; // moments of C^k zeta
  ok=ok&&c[5]==x&&x&&mo[0];for(int k=0;k<5;k++)ok=ok&&mo[k+1]==x*mo[k]%P; if(!ok){bad++;if(bad<4){printf("counterexample: c=");for(int i=0;i<7;i++)printf("%d ",c[i]);printf("\n");}}
  for(int l=1;l<=5;l++)if(rankF(l,7)!=d[l]){printf("rank error\n");exit(1);}
  // by-product: a ninth stage with dim F_7 = 7
  ninthtried++; if(rankF(6,7)!=7)return; for(I cm=0;cm<P;cm++){M S=sol(7,cm,6);if(!complement(7,cm,S).empty())ninth++;}}
// row on the first n stages orthogonal to F at level l (rank n-1): are two adjacent ones of its moments (levels 0..l) zero?
static long long adj[12];
static bool adjacent(int l,int n){M m;for(int q=1;q<=l;q++)for(int w=0;w<nw[q]-1;w++){V r(n);for(int s=0;s<n;s++)r[s]=(col[s][q][w]+(P-W[q][w][2])*col[s][q][nw[q]-1])%P;m.push_back(r);}
  vector<int>pv;int r=rref(m,n,pv);if(r!=n-1||pv[n-2]!=n-2){printf("adjacent: rank\n");exit(1);}V v(n,0);v[n-1]=1;for(int i=0;i<n-1;i++)v[i]=(P-m[i][n-1])%P;
  V mo(l+1,0);for(int k=0;k<=l;k++)for(int s=0;s<n;s++)mo[k]=(mo[k]+v[s]*col[s][k][nw[k]-1])%P;for(int k=0;k<l;k++)if(!mo[k]&&!mo[k+1])return true;return false;}
static void go(int m){ cnt[m]++; if(m==7){check8();return;}
  if(m==3&&d[2]==2&&d[3]==3&&adjacent(2,3)){adj[3]++;return;}   // Step 1 of "Opening" excludes this (through "Visible", which the first stages do not see)
  // two adjacent zeros for the row below (wA or zA relation: al' w_k = U_{k+1}/(k+1)) imply two adjacent zeros for u, so discard early (dim F_4 = 4, dim F_3 = 3)
  if(m==4&&d[2]==3&&adjacent(2,4)){adj[4]++;return;} if(m==5&&d[3]==4&&adjacent(3,5)){adj[5]++;return;}
  if(m==6&&adjacent(4,6)){adj[6]++;return;}                      // first statement of Lemma 2, also through "Visible" 
  uniform_real_distribution<double>U(0,1);
  for(I cm=0;cm<P;cm++){ if(m==1&&c3>=0&&cm!=c3)continue; M S=sol(m,cm,5);M B=complement(m,cm,S);int k=B.size();if(!k)continue;
    for(int lead=0;lead<k;lead++){long long N=1;for(int j=lead+1;j<k;j++)N*=P;for(long long t=0;t<N;t++){ if(keep<1&&m>=2&&m<=5&&U(rng)>keep)continue;
      V v=B[lead];long long u=t;for(int j=lead+1;j<k;j++){I f=u%P;u/=P;if(f)for(size_t s=0;s<v.size();s++)v[s]=(v[s]+f*B[j][s])%P;}
      setstage(m,cm,v,6);bool ok=true;for(int l=1;l<=5&&ok;l++)if(d[l]==m+1&&rankF(l,m+1)!=m+1)ok=false;else if(d[l]>m+1&&l>=m+1&&rankF(l,m+1)!=m+1)ok=false; 
      if(ok)go(m+1);}}}}
int main(int ac,char**av){assert(ac==10||ac==11);if(ac==11)c3=atoi(av[10]);P=atoi(av[1]);L0=atoi(av[2]);for(int i=0;i<5;i++)d[i+1]=atoi(av[3+i]);d[6]=7;keep=atof(av[8]);rng.seed(atoi(av[9]));
  inv_[1]=1;for(I i=2;i<P;i++)inv_[i]=(P-(P/i)*inv_[P%i]%P)%P;
  W[0]={{0,0,1}};nw[0]=1;for(int l=1;l<=6;l++){int deg=l-1+L0;for(int let=0;let<2;let++)for(int w=0;w<nw[l-1];w++)W[l].push_back({let,w,let==0?W[l-1][w][2]*inv_[(deg+1)%P]%P:W[l-1][w][2]});nw[l]=W[l].size();}
  V v(1,1);setstage(0,1,v,6);assert(rankF(1,1)==1);go(1);
  printf("P=%d L0=%d dims %d %d %d %d %d keep %g seed %s c3 %d: prefixes with 1..6 stages:",P,L0,d[1],d[2],d[3],d[4],d[5],keep,av[9],c3);for(int i=1;i<=6;i++)printf(" %lld",cnt[i]);
  printf("; discarded because two adjacent moments vanish: u_3: %lld, z: %lld, w: %lld, u: %lld",adj[3],adj[4],adj[5],adj[6]);printf("; openings with 7 stages (2..8): %lld, violating the claim: %lld; extended to stage 9 with dim F_7=7: %lld of %lld\n",surv,bad,ninth,ninthtried);}
