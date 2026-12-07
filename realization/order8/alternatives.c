/* Exhaustive test over F_P of Lemma 3 (moment alternatives) of PROOF.md, from the definitions.
   Data: A strictly lower triangular, C diagonal, eta_i in {0,1} (eta_1=1), A eta = C eta/(mu+1), normalized c_2 = 1.
   F_{k+1} = F_k + A F_k + C F_k + <A C^k eta - C^{k+1} eta/(mu+k+1)>, F_1 = 0.
   For every irreducible (q+1)-stage datum whose prefixes of r = 3..q stages all carry a nonzero row on 2..r killing F_{r-1} (otherwise vA = 0 or, for q = 5, vAA = 0, and (o) or (i) is trivial),
   and every row v on 2..q+1 killing F_q: classify the moments M_k = v C^k eta.  Also tests Lemma 2 (prefix) at every prefix.
   relaxed=1 drops the diagonality of C at the entry (q+1,q) (positive control: the list must then fail).
   usage: ./alternatives P mu q relaxed */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 8
typedef int V[N];
static int P,mu,q,relaxed,inv[4096]; static int A[N][N],C[N][N],eta[N];
static long cnt[6],nd[N+1],big;
static int md(long x){x%=P;return x<0?x+P:x;}
static int add(int (*B)[N],int d,int*v,int r){ /* insert v in echelon basis B (each with pivot normalized, stored pivot = first nonzero) */
  int w[N]; memcpy(w,v,sizeof w);
  for(int i=0;i<d;i++){int p=0; while(!B[i][p])p++; int f=w[p]; if(f) for(int j=0;j<r;j++) w[j]=md(w[j]-(long)f*B[i][j]);}
  int p=0; while(p<r&&!w[p])p++; if(p==r) return d; int f=inv[w[p]]; memset(B[d],0,sizeof(V)); for(int j=0;j<r;j++) B[d][j]=md((long)w[j]*f); return d+1; }
static void mul(int M[N][N],int*v,int*o,int r){for(int i=0;i<r;i++){long s=0;for(int j=0;j<=i;j++)s+=(long)M[i][j]*v[j];o[i]=md(s);} for(int i=r;i<N;i++)o[i]=0;}
static int Fsp(int k,int r,int B[N][N]){ int d=0; V z,y,a; memcpy(z,eta,sizeof z); for(int i=r;i<N;i++)z[i]=0;
  for(int j=1;j<k;j++){ /* F_j -> F_{j+1} */ int e=d; V t; for(int i=0;i<e;i++){memcpy(t,B[i],sizeof t); mul(A,t,y,r); d=add(B,d,y,r); mul(C,t,y,r); d=add(B,d,y,r);}
    mul(C,z,y,r); memcpy(z,y,sizeof z); /* z=C^j eta */ mul(A,z,a,r); mul(C,z,y,r); int f=inv[md(mu+j+1)]; for(int i=0;i<r;i++)a[i]=md(a[i]-(long)f*y[i]); d=add(B,d,a,r);} 
  for(int i=0;i<d;i++) if(B[i][0]){puts("F not zero at stage 1");exit(1);} return d; }
static int irr(int r){int B[N][N],d=0;V y,t; V e; memcpy(e,eta,sizeof e); for(int i=r;i<N;i++)e[i]=0; mul(C,e,y,r); d=add(B,d,y,r); for(int i=0;i<d;i++){memcpy(t,B[i],sizeof t);mul(A,t,y,r);d=add(B,d,y,r);mul(C,t,y,r);d=add(B,d,y,r);} return d==r-1;}
static int rows(int k,int r,int R[N][N]){ /* rows on 2..r killing F_k */ int B[N][N]; int d=Fsp(k,r,B); /* reduce fully */
  int piv[N]; for(int i=0;i<d;i++){int p=0;while(!B[i][p])p++;piv[i]=p;} for(int i=d-1;i>=0;i--)for(int l=0;l<d;l++)if(l!=i&&B[l][piv[i]]){int f=B[l][piv[i]];for(int j=0;j<r;j++)B[l][j]=md(B[l][j]-(long)f*B[i][j]);}
  int n=0; for(int c=1;c<r;c++){int is=0;for(int i=0;i<d;i++)is|=piv[i]==c; if(is)continue; memset(R[n],0,sizeof(V)); R[n][c]=1; for(int i=0;i<d;i++)R[n][piv[i]]=md(-B[i][c]); n++;}
  for(int a=0;a<n;a++)for(int i=0;i<d;i++){long s=0;for(int j=0;j<r;j++)s+=(long)R[a][j]*B[i][j]; if(s%P){puts("null");exit(1);}} return n;}
static void leaf(void){ int r=q+1,R[N][N]; int n=rows(q,r,R); if(!n){cnt[5]++;return;} if(n>1){big++;return;}
  int M[N]; V z,y; memcpy(z,eta,sizeof z); for(int k=1;k<=q;k++){mul(C,z,y,r);memcpy(z,y,sizeof z);long s=0;for(int j=0;j<r;j++)s+=(long)R[0][j]*z[j];M[k]=md(s);}
  int lo=1,i1=1,i2=1,ge=1; for(int k=2;k<=q;k++){if(M[k])lo=0; if(k>=3&&M[k])i1=0; if(k<q&&M[k])i2=0;} int c=C[r-1][r-1]; for(int k=1;k<q;k++) if(md(M[k+1]-(long)c*M[k]))ge=0; if(!c||C[r-2][r-2]!=c)ge=0;
  if(lo)cnt[0]++; else if(i1)cnt[1]++; else if(i2)cnt[2]++; else if(ge)cnt[3]++; else cnt[4]++; }
static void stage(int r){ /* choose stage r (1-based) */ int m=1; for(int i=0;i<r-2;i++)m*=P; int rel=(relaxed&&r==q+1)?P:1;
  for(int e=(r==2);e<2;e++)for(int c=0;c<P;c++){ if(r==2&&c!=1)continue; for(int sub=0;sub<rel;sub++)for(int x=0;x<m;x++){
    eta[r-1]=e; memset(A[r-1],0,sizeof(V)); memset(C[r-1],0,sizeof(V)); C[r-1][r-1]=c; if(sub)C[r-1][r-2]=sub; int y=x; long s=0; for(int j=1;j<r-1;j++){A[r-1][j]=y%P;y/=P;s+=(long)A[r-1][j]*eta[j];}
    long ce=(long)c*e+(long)C[r-1][r-2]*eta[r-2]*(sub?1:0); A[r-1][0]=md(ce%P*inv[md(mu+1)]-s);
    if(!irr(r))continue; nd[r]++; int R[N][N]; if(rows(r,r,R)){puts("Lemma 2 fails");if(!relaxed)exit(1);}
    if(r==q+1){leaf();continue;} if(r>=3&&!rows(r-1,r,R))continue; stage(r+1);} } }
int main(int c,char**v){P=atoi(v[1]);mu=atoi(v[2]);q=atoi(v[3]);relaxed=atoi(v[4]); if(P<=mu+q){puts("P too small");return 1;} for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
  memset(A,0,sizeof A);memset(C,0,sizeof C);eta[0]=1; stage(2);
  printf("P=%d mu=%d q=%d relaxed=%d: irreducible (q+1)-stage data visited %ld; no row %ld; (o) %ld (i) %ld (ii) %ld (iii) %ld; outside the list %ld; row space of dimension >1: %ld\n",P,mu,q,relaxed,nd[q+1],cnt[5],cnt[0],cnt[1],cnt[2],cnt[3],cnt[4],big); return (!relaxed)&&(cnt[4]||big||(q>=5&&cnt[3])); }
