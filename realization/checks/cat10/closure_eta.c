/* Exhaustive test over F_p (p=7: complete) of Lemma 1 (dim F_5 >= 5) for DATA, i.e. eta_i = 0 allowed after stage 1.
 * All five-stage irreducible prefixes with dim F_2,F_3,F_4 = 1,2,3 (c_2=1, eta_i in {0,1}).  If dim F_5 = 4 on the whole datum, F_5 restricts isomorphically to
 * stages 2..5, so stage i evaluates w as phi_i.D(w) + eta_i lam_w c_i^|w|.  Closure over all nodes x and eta in {0,1} gives the largest possible
 * rank of stage evaluations on words of length <= 5; separation through 5 needs rank 6+4 = 10.     usage: closure_eta p [K=5|4]
 * (K=4 is a positive control: prefixes of 4 stages with dim F_3=2, words of length <=4, separation needs rank 5+3=8, which must occur.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int p,inv[32]; 
static int md(int x){x%=p;return x<0?x+p:x;}
typedef struct {int n,m; int v[16][8],pc[16];} Sp;            /* echelon basis of a subspace of K^m */
static int add(Sp*S,const int*w){int x[8];memcpy(x,w,sizeof(int)*S->m);
  for(int i=0;i<S->n;i++){int f=x[S->pc[i]];if(f)for(int j=0;j<S->m;j++)x[j]=md(x[j]-f*S->v[i][j]);}
  int j=0;while(j<S->m&&!x[j])j++;if(j==S->m)return 0;int iv=inv[x[j]];for(int k=0;k<S->m;k++)x[k]=x[k]*iv%p;
  for(int i=0;i<S->n;i++){int f=S->v[i][j];if(f)for(int k=0;k<S->m;k++)S->v[i][k]=md(S->v[i][k]-f*x[k]);}
  memcpy(S->v[S->n],x,sizeof(int)*S->m);S->pc[S->n++]=j;return 1;}
static int in(const Sp*S,const int*w){Sp T=*S;return !add(&T,w);}
static void ann(const Sp*S,Sp*N){N->n=0;N->m=S->m;int isp[8]={0};for(int i=0;i<S->n;i++)isp[S->pc[i]]=1;
  for(int f=0;f<S->m;f++)if(!isp[f]){int x[8]={0};x[f]=1;for(int i=0;i<S->n;i++)x[S->pc[i]]=md(-S->v[i][f]);add(N,x);}}
static int eq(const Sp*A,const Sp*B){if(A->n!=B->n)return 0;for(int i=0;i<A->n;i++)if(!in(B,A->v[i]))return 0;return 1;}
static int a[5][5],c[5],y[5];                                  /* index 0..4 = stages 2..6 */
static void mulA(int r,const int*x,int*z){for(int i=0;i<r;i++){int s=0;for(int j=0;j<i;j++)s+=a[i][j]*x[j];z[i]=s%p;}}
/* returns dims and spaces on the prefix of r stages after the first */
static int test(int r,Sp F[5]){ int pw[6][8],z[8];
  for(int i=0;i<r;i++){int w=y[i];for(int k=1;k<=4;k++){pw[k][i]=w;w=w*c[i]%p;}}
  Sp E={0};E.m=r;add(&E,pw[1]);for(int it=0;it<r;it++){int n=E.n;for(int i=0;i<n;i++){int x[8];memcpy(x,E.v[i],sizeof x);mulA(r,x,z);add(&E,z);for(int j=0;j<r;j++)z[j]=x[j]*c[j]%p;add(&E,z);}}
  if(E.n<r)return 0;
  F[1].n=0;F[1].m=r;
  for(int k=1;k<=3;k++){F[k+1]=F[k];for(int i=0;i<F[k].n;i++){mulA(r,F[k].v[i],z);add(&F[k+1],z);for(int j=0;j<r;j++)z[j]=F[k].v[i][j]*c[j]%p;add(&F[k+1],z);}
    mulA(r,pw[k],z);for(int j=0;j<r;j++)z[j]=md(z[j]-inv[k+1]*pw[k+1][j]);add(&F[k+1],z);
    if(F[k+1].n>k)return 0;                                    /* dim F_{k+1} must equal k (total); on a prefix it can be at most k */
    if(r>=k && F[k+1].n<(k<r?k:r)){printf("VIOLATION of Lemma 2: r=%d k=%d\n",r,k);exit(1);} }
  return 1;}

static int K,NW,len[64],par[64],let[64],lam[64],start[8],eta[6];
static void words(void){len[0]=0;lam[0]=1;par[0]=-1;len[1]=1;lam[1]=1;par[1]=0;let[1]=0;start[0]=0;start[1]=1;NW=2;
  for(int k=2;k<=K;k++){int b0=start[k-1],b=NW;start[k]=b;for(int w=b0;w<b;w++)for(int l=0;l<2;l++){len[NW]=k;par[NW]=w;let[NW]=l;lam[NW]=l?lam[w]:lam[w]*inv[k]%p;NW++;}}}
static int B[16][40],nb,Be[16][40],ne,bp[16];
static int addB(const int*v){int x[40];memcpy(x,v,sizeof(int)*NW);for(int i=0;i<ne;i++){int f=x[bp[i]];if(f)for(int j=0;j<NW;j++)x[j]=md(x[j]-f*Be[i][j]);}
  int j=0;while(j<NW&&!x[j])j++;if(j==NW)return 0;int iv=inv[x[j]];for(int k=0;k<NW;k++)Be[ne][k]=x[k]*iv%p;bp[ne++]=j;memcpy(B[nb++],v,sizeof(int)*NW);return 1;}
static int rrefQ(int M[][40],int n,int m,int*pc){int r=0;for(int j=0;j<m&&r<n;j++){int i=r;while(i<n&&!M[i][j])i++;if(i==n)continue;if(i!=r)for(int t=0;t<m;t++){int z=M[i][t];M[i][t]=M[r][t];M[r][t]=z;}
  int v=inv[M[r][j]];for(int t=0;t<m;t++)M[r][t]=M[r][t]*v%p;for(int q=0;q<n;q++)if(q!=r&&M[q][j]){int f=M[q][j];for(int t=0;t<m;t++)M[q][t]=md(M[q][t]-f*M[r][t]);}pc[r++]=j;}return r;}
static long hist[16],npre;
static void closure(void){int n=K-1,val[6][40],D[40][8];npre++;nb=ne=0;
  for(int w=0;w<NW;w++)val[0][w]=(w==0);
  for(int i=1;i<=n;i++)for(int w=0;w<NW;w++){if(!w)val[i][w]=eta[i-1];else if(w==1)val[i][w]=y[i-1];else if(let[w])val[i][w]=c[i-1]*val[i][par[w]]%p;else{int s=0;for(int j=1;j<i;j++)s+=a[i-1][j-1]*val[j][par[w]];val[i][w]=s%p;}
    int q=lam[w]*eta[i-1]%p;for(int k=0;k<len[w];k++)q=q*c[i-1]%p;D[w][i-1]=md(val[i][w]-q);}
  for(int i=0;i<=n;i++)addB(val[i]);
  int ch=1;while(ch&&nb<2*K){ch=0;for(int x=0;x<p;x++)for(int et=0;et<2;et++){int nu=n+nb,m=0,pc[40];static int Q[40][40];int xp[8];xp[0]=1;for(int k=1;k<=K;k++)xp[k]=xp[k-1]*x%p;
    for(int w=1;w<NW;w++){int P=par[w];for(int t=0;t<=nu;t++)Q[m][t]=0;if(let[w]){for(int i=0;i<n;i++)Q[m][i]=md(D[w][i]-x*D[P][i]);}
      else{for(int i=0;i<n;i++)Q[m][i]=D[w][i];for(int j=0;j<nb;j++)Q[m][n+j]=md(-B[j][P]);Q[m][nu]=md(-et*lam[w]*xp[len[w]]);}m++;}
    int r=rrefQ(Q,m,nu+1,pc);if(r&&pc[r-1]==nu)continue;int isp[40]={0},sol[40]={0};for(int i=0;i<r;i++){isp[pc[i]]=1;sol[pc[i]]=Q[i][nu];}
    int old=nb;for(int f=-1;f<nu&&nb<2*K;f++){if(f>=0&&isp[f])continue;int z[40];memcpy(z,sol,sizeof z);if(f>=0){z[f]=(z[f]+1)%p;for(int i=0;i<r;i++)z[pc[i]]=md(z[pc[i]]-Q[i][f]);}
      int v[40];for(int w=0;w<NW;w++){int s=et*lam[w]*xp[len[w]];for(int i=0;i<n;i++)s+=z[i]*D[w][i];v[w]=s%p;}addB(v);}
    if(nb>old)ch=1;}}
  hist[nb]++;}
static int kmaxF;
static int ok(int r){Sp F[5];int z[8],pw[6][8];/* dims with F_k, k<=K-1 only */
  if(K==5)return test(r,F);
  for(int i=0;i<r;i++){int w=y[i];for(int k=1;k<=4;k++){pw[k][i]=w;w=w*c[i]%p;}}
  Sp E={0};E.m=r;add(&E,pw[1]);for(int it=0;it<r;it++){int n=E.n;for(int i=0;i<n;i++){int x[8];memcpy(x,E.v[i],sizeof x);mulA(r,x,z);add(&E,z);for(int j=0;j<r;j++)z[j]=x[j]*c[j]%p;add(&E,z);}}
  if(E.n<r)return 0;F[1].n=0;F[1].m=r;for(int k=1;k<=2;k++){F[k+1]=F[k];for(int i=0;i<F[k].n;i++){mulA(r,F[k].v[i],z);add(&F[k+1],z);for(int j=0;j<r;j++)z[j]=F[k].v[i][j]*c[j]%p;add(&F[k+1],z);}
    mulA(r,pw[k],z);for(int j=0;j<r;j++)z[j]=md(z[j]-inv[k+1]*pw[k+1][j]);add(&F[k+1],z);if(F[k+1].n>k)return 0;}return 1;}
static void stage(int i){if(i==K-1){closure();return;}long N=1;for(int j=0;j<i;j++)N*=p;
  for(c[i]=0;c[i]<p;c[i]++)for(eta[i]=0;eta[i]<2;eta[i]++){y[i]=c[i]*eta[i];for(long q=0;q<N;q++){long z=q;for(int j=0;j<i;j++){a[i][j]=z%p;z/=p;}if(ok(i+1))stage(i+1);}}}
int main(int ac,char**av){p=atoi(av[1]);K=ac>2?atoi(av[2]):5;if(p<=K)return 1;for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;words();c[0]=1;eta[0]=1;y[0]=1;stage(1);
  printf("p=%d K=%d prefixes %ld; separation needs rank %d; histogram of maximal rank:",p,K,npre,2*K);for(int r=0;r<16;r++)if(hist[r])printf(" %d:%ld",r,hist[r]);printf("\n");return 0;}
