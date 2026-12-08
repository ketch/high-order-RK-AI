// ladder.cpp: search for counterexamples to Proposition 4 of growth9/NOTES.md and to the first step of Proposition 5, on small blocks of stages.
// Own code. Only the facts that the proof uses are imposed, so the statement tested is STRONGER than Proposition 4 (and the same for every k).
// Block: e earlier stages (no condition at all), then b1..b6. A strictly lower triangular, C diagonal, over F_P.
//   psi, chi: any rows that end at b1, b2.  M = <psi,chi>.
//   g1 (ends at b3): g1 A, g1(C-y1) in M.          g2 (ends at b4): g2 A, g2(C-y2) in M+<g1>.      G = <g1,g2>
//   f1 (ends at b5): f1 A, f1(C-x) in G.           f2 (ends at b6): f2 A, f2(C-x') in G+<f1>.
//   hypotheses: 1 gZ = 0 for g1, g2;  2 fZ = 0 for f1, f2;  4 A injective on <psi,chi,g1>;  8 A injective on G+<f1> and on <f1,f2>;
//               16 no two independent rows of G with rC = xr, same x;  32 the same for <f1,f2>.      Z = A^2-CA+AC, computed from the matrices.
// A row r that ends at i is built from rA = L, r(C-c_i) = m: entries r_j = m_j/(c_j-c_i); at stages with node c_i m must vanish, and r_j = 0 there by a
// change of basis among stages with equal nodes. Row i of A is then L-(r without its last entry)A. So all such rows are enumerated.
// usage: ladder P e MODE DROP NBASE SEED    MODE 4: Proposition 4;  MODE 5: a row of order k+2 at b4, directly after g1 (Proposition 5, "stage 14 has order 8")
//        DROP: sum of the hypotheses that are dropped (controls);  NBASE = 0: all bases, otherwise that many random bases
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <ctime>
typedef long long ll;
const int NM=9; int P,e,MODE,DROP,N; int A[NM][NM],c[NM]; int inv_[64];
typedef int Row[NM];
static inline int md(int x){x%=P;return x<0?x+P:x;}
static void mulA(const Row r,Row o){for(int j=0;j<NM;j++){int s=0;for(int i=j+1;i<N;i++)s+=r[i]*A[i][j];o[j]=s%P;}}
static void mulC(const Row r,Row o){for(int j=0;j<NM;j++)o[j]=j<N?r[j]*c[j]%P:0;}
static bool Zzero(const Row r){Row a,b,d,f,g;mulA(r,a);mulA(a,b);mulC(r,d);mulA(d,f);mulC(a,g);for(int j=0;j<N;j++)if(md(b[j]-f[j]+g[j]))return false;return true;}
static int rankR(Row*v,int n){int M[8][NM];for(int i=0;i<n;i++)memcpy(M[i],v[i],sizeof(Row));int r=0;for(int j=0;j<N&&r<n;j++){int p=-1;for(int i=r;i<n;i++)if(M[i][j]){p=i;break;}if(p<0)continue;
  if(p!=r)for(int k=0;k<NM;k++){int t=M[p][k];M[p][k]=M[r][k];M[r][k]=t;}int iv=inv_[M[r][j]];for(int i=r+1;i<n;i++)if(M[i][j]){int f=M[i][j]*iv%P;for(int k=0;k<NM;k++)M[i][k]=md(M[i][k]-f*M[r][k]);}r++;}return r;}
static bool injA(const Row*v,int n){Row o[8];for(int i=0;i<n;i++)mulA(v[i],o[i]);return rankR(o,n)==n;}
static bool twoEig(const Row r1,const Row r2){for(int x=0;x<P;x++){bool ok=true;for(int j=0;j<N&&ok;j++)if((r1[j]||r2[j])&&c[j]!=x)ok=false;if(ok)return true;}return false;}
Row B[6];  // psi chi g1 g2 f1 f2
ll cnt[8]; bool shown=false,cut=false; double lim=20;   // lim: CPU seconds; a run that is cut off says so
static bool late(){if(!cut&&clock()/(double)CLOCKS_PER_SEC>lim)cut=true;return cut;}
static void show(){printf("  example: nodes");for(int i=0;i<N;i++)printf(" %d",c[i]);printf("  A rows:");for(int i=1;i<N;i++){printf(" [");for(int j=0;j<i;j++)printf("%d%s",A[i][j],j<i-1?",":"");printf("]");}printf("\n");}
// extend by a row ending at stage i, with L and m in the span of the rows B[lo..hi-1]; t = index of the new row
static void level(int t);
static void extend(int t,int lo,int hi){int i=e+t,n=hi-lo;int q=1;for(int a=0;a<n;a++)q*=P;
  for(int y=0;y<P;y++)for(int mi=0;mi<q;mi++){if(late())return;Row m;memset(m,0,sizeof m);int x=mi;for(int a=0;a<n;a++){int f=x%P;x/=P;if(f)for(int j=0;j<i;j++)m[j]+=f*B[lo+a][j];}
    bool ok=true;for(int j=0;j<i;j++){m[j]%=P;if(m[j]&&c[j]==y){ok=false;break;}}if(!ok)continue;
    Row r;memset(r,0,sizeof r);for(int j=0;j<i;j++)if(m[j])r[j]=m[j]*inv_[md(c[j]-y)]%P;
    N=i;Row rA;mulA(r,rA);
    for(int li=0;li<q;li++){Row L;memset(L,0,sizeof L);int z=li;for(int a=0;a<n;a++){int f=z%P;z/=P;if(f)for(int j=0;j<i;j++)L[j]+=f*B[lo+a][j];}
      N=i+1;c[i]=y;for(int j=0;j<i;j++)A[i][j]=md(L[j]-rA[j]);memcpy(B[t],r,sizeof(Row));B[t][i]=1;
      int zb=t<4?1:2; bool isF=(t>=4)||(MODE==5&&t==3); if(isF)zb=2;
      if(!(DROP&zb)&&!Zzero(B[t]))continue;
      level(t);}
    N=i;}}
static void level(int t){ // row t has just been added
  if(t==2){if(!(DROP&4)&&!injA(B,3))return;cnt[2]++;if(MODE==5)extend(3,2,3);else extend(3,0,3);return;}
  if(MODE==5&&t==3){if(!(DROP&8)&&!injA(B+2,2))return;cnt[3]++;if(!shown){shown=true;show();}return;}
  if(t==3){if(!(DROP&8)&&!injA(B+2,2))return;if(!(DROP&16)&&twoEig(B[2],B[3]))return;cnt[3]++;extend(4,2,4);return;}
  if(t==4){if(!(DROP&8)&&!injA(B+2,3))return;cnt[4]++;extend(5,2,5);return;}
  if(t==5){if(!(DROP&8)&&!injA(B+4,2))return;if(!(DROP&32)&&twoEig(B[4],B[5]))return;cnt[5]++;if(!shown){shown=true;show();}}}
int main(int ac,char**av){P=atoi(av[1]);e=atoi(av[2]);MODE=atoi(av[3]);DROP=atoi(av[4]);ll nb=atoll(av[5]);std::mt19937_64 R(atoi(av[6]));
  for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
  int k=e+2; int nv=k+k*(k-1)/2+e+e+1; // nodes, A block, entries of psi and chi before the last
  ll tot=1;bool big=false;for(int i=0;i<nv;i++){tot*=P;if(tot>(1LL<<50)){big=true;break;}} if(!nb&&big)return 1; ll M=nb?nb:tot,done=0;
  for(ll s=0;s<M;s++){ if(late())break; done++;
    int v[40];ll x=s;for(int i=0;i<nv;i++){if(nb)v[i]=R()%P;else{v[i]=x%P;x/=P;}}
    int p=0;memset(A,0,sizeof A);memset(B,0,sizeof B);for(int i=0;i<k;i++)c[i]=v[p++];for(int i=0;i<k;i++)for(int j=0;j<i;j++)A[i][j]=v[p++];
    for(int j=0;j<e;j++)B[0][j]=v[p++];B[0][e]=1;for(int j=0;j<=e;j++)B[1][j]=v[p++];B[1][e+1]=1;
    // entries at stages with the same node as the last stage are 0 by a change of basis
    bool skip=false;for(int j=0;j<e;j++)if(B[0][j]&&c[j]==c[e])skip=true;for(int j=0;j<=e;j++)if(B[1][j]&&c[j]==c[e+1])skip=true;if(skip)continue;
    N=k;cnt[1]++;extend(2,0,2);}
  printf("P=%d e=%d mode=%d dropped=%d %s bases %lld of %s%s: (psi,chi) %lld, g1 %lld, %s %lld, f1 %lld, f1 and f2 %lld\n",P,e,MODE,DROP,nb?"random":"all",done,nb?"-":"all",cut?" (time limit)":"",cnt[1],cnt[2],MODE==5?"row of order k+2 at b4 (excluded)":"g2",cnt[3],cnt[4],cnt[5]);
  return 0;}
