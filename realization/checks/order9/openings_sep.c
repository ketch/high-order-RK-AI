/* Exhaustive check over F_p of Lemmas 3 and 4 of order9/PROOF.md on six-stage openings (stages 2..6; y = C eta, y_i in {0,1}, y_i = 0 if c_i = 0, c_2 = 1).
   Own code.  F_{k+1} = F_k + A F_k + C F_k + <A C^{k-1} y - C^k y/(k+1)>.  For each irreducible opening with dim F_2,F_3,F_4 = 1,2,3:
   s = moments of p (stages 2..4, kills F_3); sparse = (s1=s2=0 or s2=s3=0); sep = C^{k-1} y, k=1..3, independent modulo F_3; dim F_5.
   Asserts: sparse => not sep (part (a)); sep => c_4 = c_5 != 0, uC = c u, geometric moments (Lemma 3); sep => dim F_5 on stages 2..6 is 5 (Lemma 4).
   Also counts with the multiplicity 2^{#(i >= 3: c_i = 0)} to compare with order9/openings_test.c, which enumerates eta_i in {0,1} also when c_i = 0.
   cc -O3 -o /path/openings_sep openings_sep.c; ./openings_sep 7 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 5
static int p,iv[64],c[N],y[N],a[N][N];
typedef struct{int n,v[N][N],pc[N];}Sp;
static int ins(Sp*S,const int*w,int m){int x[N];memcpy(x,w,m*sizeof(int));
 for(int i=0;i<S->n;i++){int f=x[S->pc[i]];if(f)for(int j=0;j<m;j++)x[j]=((x[j]-f*S->v[i][j])%p+p)%p;}
 int j=0;while(j<m&&!x[j])j++;if(j==m)return 0;int g=iv[x[j]];for(int k=0;k<m;k++)x[k]=x[k]*g%p;
 for(int i=0;i<S->n;i++){int f=S->v[i][j];if(f)for(int k=0;k<m;k++)S->v[i][k]=((S->v[i][k]-f*x[k])%p+p)%p;}
 memcpy(S->v[S->n],x,m*sizeof(int));S->pc[S->n++]=j;return 1;}
static void mA(const int*x,int*z,int m){for(int i=0;i<m;i++){int s=0;for(int j=0;j<i;j++)s+=a[i][j]*x[j];z[i]=s%p;}}
static void mC(const int*x,int*z,int m){for(int i=0;i<m;i++)z[i]=c[i]*x[i]%p;}
static int Q[7][N];                                  /* Q[k] = C^k eta on stages 2.. , k>=1 */
static void pows(int m){for(int i=0;i<m;i++){Q[1][i]=y[i];for(int k=2;k<7;k++)Q[k][i]=Q[k-1][i]*c[i]%p;}}
static void step(const Sp*F,int k,Sp*G,int m){*G=*F;int z[N];for(int i=0;i<F->n;i++){mA(F->v[i],z,m);ins(G,z,m);mC(F->v[i],z,m);ins(G,z,m);}
 mA(Q[k],z,m);for(int i=0;i<m;i++)z[i]=((z[i]-iv[k+1]*Q[k+1][i])%p+p)%p;ins(G,z,m);}
static int irr(int m){Sp E;E.n=0;ins(&E,Q[1],m);for(int t=0;t<m;t++){Sp G=E;int z[N];for(int i=0;i<G.n;i++){mA(G.v[i],z,m);ins(&E,z,m);mC(G.v[i],z,m);ins(&E,z,m);}}return E.n==m;}
static int dims(int m,Sp*F){pows(m);if(!irr(m))return 0;F[1].n=0;for(int k=1;k<4;k++){step(&F[k],k,&F[k+1],m);if(F[k+1].n>k)return 0;
  if(F[k+1].n!=(k<m?k:m)){printf("LEMMA 2 FAILS\n");exit(1);}}return 1;}
static int anni(const Sp*F,int m,int*u){             /* the row on the first m of the stages killing F (F restricted has rank m-1) */
 Sp G;G.n=0;for(int i=0;i<F->n;i++)ins(&G,F->v[i],m);if(G.n!=m-1)return 0;int is[N]={0},f=0;for(int i=0;i<G.n;i++)is[G.pc[i]]=1;while(is[f])f++;
 memset(u,0,N*sizeof(int));u[f]=1;for(int i=0;i<G.n;i++)u[G.pc[i]]=(p-G.v[i][f])%p;return 1;}
static long n6,m6,nsep,msep,nsp,nG,nF5bad;
static void leaf(const Sp*F){int u[N],q[N],s[4]={0},mo[5]={0};
 if(!anni(&F[3],3,q)||!anni(&F[4],4,u)){printf("dim of rows FAILS\n");exit(1);}
 for(int k=1;k<4;k++){for(int i=0;i<3;i++)s[k]+=q[i]*Q[k][i];s[k]%=p;} for(int k=1;k<5;k++){for(int i=0;i<4;i++)mo[k]+=u[i]*Q[k][i];mo[k]%=p;}
 int sparse=(!s[1]&&!s[2])||(!s[2]&&!s[3]); Sp S=F[3];int sep=1;for(int k=1;k<4;k++)sep&=ins(&S,Q[k],N);
 Sp F5;step(&F[4],4,&F5,N); int G=c[2]==c[3]&&c[3]&&mo[1];for(int i=0;i<4;i++)if(u[i]*(c[i]-c[3])%p)G=0; for(int k=1;k<4;k++)if(mo[k+1]!=mo[k]*c[3]%p)G=0;
 for(int k=1;k<3;k++)if((k+2)*s[k+1]%p!=(k+1)*c[3]%p*s[k]%p)G=0; if(!s[1])G=0;
 int mu=1;for(int i=1;i<N;i++)if(!c[i])mu*=2; n6++;m6+=mu;if(sep){nsep++;msep+=mu;}nsp+=sparse;nG+=G;
 if(sparse&&sep){printf("PART (a) FAILS\n");exit(1);} if(sep&&!G){printf("LEMMA 3 FAILS\n");exit(1);} if(sep&&F5.n!=5){printf("LEMMA 4 FAILS\n");exit(1);} if(F5.n<5)nF5bad++;}
static void go(int i){Sp F[6];if(i==N){if(!dims(N,F))abort();leaf(F);return;}long T=1;for(int j=0;j<i;j++)T*=p;
 for(c[i]=0;c[i]<p;c[i]++)for(y[i]=0;y[i]<=(c[i]!=0);y[i]++)for(long t=0;t<T;t++){long z=t;for(int j=0;j<i;j++){a[i][j]=z%p;z/=p;}if(dims(i+1,F))go(i+1);}}
int main(int n,char**v){p=atoi(v[1]);for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)iv[i]=j;c[0]=1;y[0]=1;go(1);
 printf("F_%d: openings %ld (with multiplicity %ld); separated %ld (with multiplicity %ld); sparse %ld; type (G) %ld; non-separated openings with dim F_5 < 5: %ld\nno violation\n",p,n6,m6,nsep,msep,nsp,nG,nF5bad);return 0;}
