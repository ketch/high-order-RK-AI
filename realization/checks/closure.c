/* Exhaustive / random test of the surplus lemma over F_p (p > K), independent of the note's proof.
 *
 * Claim tested (K=5): there is no irreducible tableau with dim F_{K-1}=K-2, dim F_K=K-1 and separation through degree K.
 * For K=3 and K=4 such tableaux exist (positive controls).
 *
 * If dim F_K = K-1 on an irreducible tableau, restriction of F_K to stages 2..K is an isomorphism, so any later stage i
 * evaluates a word w of length k<=K as  val_i(w) = phi_i . D(w) + lambda_w x_i^k,  D(w) = defects of w at stages 2..K.
 * For a given node x the conditions  val(Cw) = x val(w),  val(Aw) = sum_j a_j val_j(w)  are linear in (phi, a).
 * Adding a stage only enlarges the set of admissible later stages, so a closure computation over all x in F_p finds the
 * largest possible span of stage evaluations.  Separation through K  <=>  that span has dimension (K+1)+(K-1) = 2K.
 *
 * usage: closure K p mode seed_or_0 nsamples   mode: all = all prefixes with c_2=1 (scaling); rnd = random prefixes
 *        prune (K=5) = all prefixes with c_2=1 and dim F_3 = 2 on stages 1..4 (necessary: separation forces strict growth)
 *        (rnd draws each node from a random 3-element set containing 0 half of the time, to hit coincident nodes)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
typedef unsigned char u8; 
static int K,p,inv[64],NW,len[64],par[64],let[64],lam[64],start[8];
static unsigned long long rs; static unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>33);}
static void words(void){ NW=0; len[0]=0;lam[0]=1;par[0]=-1;start[0]=0;NW=1; start[1]=1;len[1]=1;lam[1]=1;par[1]=0;let[1]=0;NW=2;
  for(int k=2;k<=K;k++){int a=start[k-1],b=NW;start[k]=b;for(int w=a;w<b;w++)for(int l=0;l<2;l++){len[NW]=k;par[NW]=w;let[NW]=l;lam[NW]=l?lam[w]:lam[w]*inv[k]%p;NW++;}} start[K+1]=NW;}
static int md(int x){x%=p;return x<0?x+p:x;}
/* row reduce M (n rows, m cols); returns rank, pivot columns */
static int rref(int M[][40],int n,int m,int *pc){int r=0;for(int j=0;j<m&&r<n;j++){int i=r;while(i<n&&!M[i][j])i++;if(i==n)continue;
  if(i!=r)for(int t=0;t<m;t++){int z=M[i][t];M[i][t]=M[r][t];M[r][t]=z;}
  int v=inv[M[r][j]];for(int t=j;t<m;t++)M[r][t]=M[r][t]*v%p;
  for(int q=0;q<n;q++)if(q!=r&&M[q][j]){int f=M[q][j];for(int t=j;t<m;t++)M[q][t]=md(M[q][t]-f*M[r][t]);}
  pc[r++]=j;}return r;}
static int addbasis(int B[][40],int *nb,const int *v){int M[24][40],pc[40];int n=*nb;for(int i=0;i<n;i++)memcpy(M[i],B[i],sizeof(int)*NW);memcpy(M[n],v,sizeof(int)*NW);
  int r=rref(M,n+1,NW,pc);if(r>n){memcpy(B[n],v,sizeof(int)*NW);*nb=n+1;return 1;}return 0;}
static long cnt[4][16]; static long tot,nirr,nF; static int mxshow=0;
static void prefix(int a[8][8]){
  int c[8],val[8][40],pw[8][8];tot++;
  for(int i=0;i<K;i++){int s=0;for(int j=0;j<i;j++)s+=a[i][j];c[i]=s%p;pw[i][0]=1;for(int k=1;k<=K;k++)pw[i][k]=pw[i][k-1]*c[i]%p;}
  for(int i=0;i<K;i++)for(int w=0;w<NW;w++){ if(w==0)val[i][w]=1; else if(w==1)val[i][w]=c[i]; else if(let[w])val[i][w]=c[i]*val[i][par[w]]%p; else {int s=0;for(int j=0;j<i;j++)s+=a[i][j]*val[j][par[w]];val[i][w]=s%p;}}
  int D[40][8],M[40][40],pc[40];
  for(int w=0;w<NW;w++)for(int i=1;i<K;i++)D[w][i-1]=md(val[i][w]-lam[w]*pw[i][len[w]]);
  /* irreducible: words of length 1..K-1 span stages 2..K */
  {int n=0;for(int w=1;w<start[K];w++,n++)for(int i=1;i<K;i++)M[n][i-1]=val[i][w]; if(rref(M,n,K-1,pc)<K-1)return;} nirr++;
  {int n=0;for(int w=0;w<NW;w++,n++)memcpy(M[n],D[w],sizeof(int)*(K-1)); int r=rref(M,n,K-1,pc); if(r!=K-1){printf("VIOLATION of W_{r+1}=Ke_1\n");exit(1);}}
  int u[8]={0},cls=0;
  {int n=0;for(int w=0;w<start[K];w++,n++)memcpy(M[n],D[w],sizeof(int)*(K-1)); int r=rref(M,n,K-1,pc); if(r==K-1)return;
   if(r!=K-2){printf("VIOLATION of dim W_K <= 1\n");exit(1);}
   /* null vector u of the reduced rows */
   int isp[8]={0};for(int i=0;i<r;i++)isp[pc[i]]=1;int f=0;while(isp[f])f++;u[f]=1;for(int i=0;i<r;i++)u[pc[i]]=md(-M[i][f]);
   if(f!=K-2){printf("VIOLATION u_K != 0\n");exit(1);} }
  nF++;
  int m[8];for(int j=1;j<K;j++){int s=0;for(int i=1;i<K;i++)s+=u[i-1]*pw[i][j];m[j]=s%p;}
  if(K==5){ if(!m[2]&&!m[3])cls=1; else if(!m[3]&&!m[4])cls=2; else { cls=3; int x=c[4]; int ok=m[1]&&m[2]&&m[3]&&m[4]&&x; for(int i=1;i<5;i++)if(u[i-1]&&c[i]!=x)ok=0; for(int j=1;j<4;j++)if(m[j+1]!=x*m[j]%p)ok=0;
      if(!ok){printf("VIOLATION of the five-stage classification\n");exit(1);} } }
  int B[24][40],nb=0;for(int i=0;i<K;i++)addbasis(B,&nb,val[i]);
  int ch=1;while(ch&&nb<2*K){ch=0;for(int x=0;x<p;x++){
    int xp[8];xp[0]=1;for(int k=1;k<=K;k++)xp[k]=xp[k-1]*x%p; int nu=K-1+nb,n=0;
    static int Q[40][40];
    for(int w=1;w<NW;w++){ int P=par[w]; for(int t=0;t<=nu;t++)Q[n][t]=0;
      if(let[w]){for(int i=0;i<K-1;i++)Q[n][i]=md(D[w][i]-x*D[P][i]);}
      else{for(int i=0;i<K-1;i++)Q[n][i]=D[w][i];for(int j=0;j<nb;j++)Q[n][K-1+j]=md(-B[j][P]);Q[n][nu]=md(-lam[w]*xp[len[w]]);}
      n++;}
    int r=rref(Q,n,nu+1,pc); if(r&&pc[r-1]==nu)continue; /* inconsistent */
    int isp[40]={0},sol[40]={0};for(int i=0;i<r;i++){isp[pc[i]]=1;sol[pc[i]]=Q[i][nu];}
    int old=nb; for(int f=-1;f<nu;f++){ if(f>=0&&isp[f])continue; int z[40];memcpy(z,sol,sizeof z); if(f>=0){z[f]=(z[f]+1)%p;for(int i=0;i<r;i++)z[pc[i]]=md(z[pc[i]]-Q[i][f]);}
      int v[40];for(int w=0;w<NW;w++){int s=lam[w]*xp[len[w]];for(int i=0;i<K-1;i++)s+=z[i]*D[w][i];v[w]=s%p;}
      if(nb<2*K)addbasis(B,&nb,v);} if(nb>old)ch=1; } }
  cnt[cls][nb]++;
  if(nb==2*K&&mxshow<1){mxshow++;printf("separated example, prefix rows:");for(int i=1;i<K;i++){printf(" [");for(int j=0;j<i;j++)printf("%d ",a[i][j]);printf("]");}printf("\n");}
}
/* rank of the defects of words of length <= 3 on stages 2..4 (K=5) */
static int rank34(int a[8][8]){int c[4],val[4][40],M[40][40],pc[40],n=0;for(int i=0;i<4;i++){int s=0;for(int j=0;j<i;j++)s+=a[i][j];c[i]=s%p;}
  for(int w=0;w<start[4];w++){for(int i=0;i<4;i++){if(w==0)val[i][w]=1;else if(w==1)val[i][w]=c[i];else if(let[w])val[i][w]=c[i]*val[i][par[w]]%p;else{int s=0;for(int j=0;j<i;j++)s+=a[i][j]*val[j][par[w]];val[i][w]=s%p;}}
    for(int i=1;i<4;i++){int q=lam[w];for(int k=0;k<len[w];k++)q=q*c[i]%p;M[n][i-1]=md(val[i][w]-q);}n++;}
  return rref(M,n,3,pc);}
int main(int ac,char**av){ assert(ac==6);K=atoi(av[1]);p=atoi(av[2]);assert(K>=3&&K<=5&&p>K&&p<64);for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;words();
  int a[8][8]={{0}};
  if(!strcmp(av[3],"all")){ a[1][0]=1;int ne=0,I[16],J[16];for(int i=2;i<K;i++)for(int j=0;j<i;j++){I[ne]=i;J[ne++]=j;}
    for(;;){prefix(a);int t=0;while(t<ne&&++a[I[t]][J[t]]==p){a[I[t]][J[t]]=0;t++;}if(t==ne)break;} }
  else if(!strcmp(av[3],"prune")){ assert(K==5);a[1][0]=1;long n4=0,k4=0;int x[5];for(x[0]=0;x[0]<p;x[0]++)for(x[1]=0;x[1]<p;x[1]++)for(x[2]=0;x[2]<p;x[2]++)for(x[3]=0;x[3]<p;x[3]++)for(x[4]=0;x[4]<p;x[4]++){
      a[2][0]=x[0];a[2][1]=x[1];a[3][0]=x[2];a[3][1]=x[3];a[3][2]=x[4];n4++;if(rank34(a)>2)continue;k4++;
      for(a[4][0]=0;a[4][0]<p;a[4][0]++)for(a[4][1]=0;a[4][1]<p;a[4][1]++)for(a[4][2]=0;a[4][2]<p;a[4][2]++)for(a[4][3]=0;a[4][3]<p;a[4][3]++)prefix(a);}
    printf("4-stage prefixes %ld, kept %ld\n",n4,k4);}
  else { assert(!strcmp(av[3],"rnd")); rs=88172645463325252ULL^(strtoull(av[4],0,10)*0x9E3779B97F4A7C15ULL);long N=atol(av[5]);
    for(long n=0;n<N;n++){int S[3]={0,(int)(1+rnd()%(p-1)),(int)(rnd()%p)},b=rnd()&1;for(int i=1;i<K;i++){int s=0;for(int j=1;j<i;j++){a[i][j]=rnd()%p;s+=a[i][j];}int ci=b?S[rnd()%3]:(int)(rnd()%p);a[i][0]=md(ci-s);}prefix(a);} }
  printf("K=%d p=%d %s: prefixes %ld, irreducible %ld, with dim F_{K-1}=K-2: %ld; separation needs rank %d\n",K,p,av[3],tot,nirr,nF,2*K);
  const char*nm[4]={"(K<5)","m2=m3=0","m3=m4=0, m2 != 0","geometric"};
  for(int q=0;q<4;q++){long s=0;for(int r=0;r<16;r++)s+=cnt[q][r];if(!s)continue;printf("  class %s:",nm[q]);for(int r=0;r<16;r++)if(cnt[q][r])printf(" rank %d: %ld",r,cnt[q][r]);printf("\n");}
}
