/* Exhaustive classification over F_p (p>=5 prime) of six-stage openings (A,C,eta): irreducible prefix, dim F_j = j-1 (j=2,3,4).
 * Written from the definitions, not from Lemmas 3,4.  Normalizations (no loss): c_2=1 (time scaling; irreducible => (C eta)_2 != 0),
 * y_i=(C eta)_i in {0,1} by diagonal conjugation, y_i=0 if c_i=0.  Column 1 of A is irrelevant (positive words vanish at stage 1).
 * F_1=0, F_{k+1}=F_k+A F_k+C F_k+<A C^k eta - C^{k+1} eta/(k+1)>.
 * For every opening: rows on stages 2..6 killing F_4, their moments on t..t^4, G = common kernel; compare with the list G1..G5.
 * usage: openings p     (p=5: exhaustive, seconds; p=7: minutes) */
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
static void moments(const int*u,int r,int*m){for(int k=0;k<4;k++){int s=0;for(int i=0;i<r;i++){int w=u[i]*y[i]%p;for(int q=0;q<k;q++)w=w*c[i]%p;s+=w;}m[k]=s%p;}}
static long cnt5[8],cnt6[8][8],n3,n4,n5,n6;static int shown[8][8];
static void show(const char*t){printf("%s c=",t);for(int i=0;i<5;i++)printf("%d ",c[i]);printf("y=");for(int i=0;i<5;i++)printf("%d ",y[i]);printf("A=");for(int i=1;i<5;i++){for(int j=0;j<i;j++)printf("%d ",a[i][j]);printf("| ");}printf("\n");}
static int type5(void){ Sp F[5],N;test(4,F);ann(&F[4],&N);if(N.n!=1){printf("VIOLATION dim R_4(5)\n");exit(1);}int m[4],s[4];moments(N.v[0],4,m);
  Sp F3r[5],N3;test(3,F3r);ann(&F3r[3],&N3);if(N3.n!=1){printf("VIOLATION dim R_3(4)\n");exit(1);}moments(N3.v[0],3,s);
  int T=0,x=c[3];
  if(c[2]==x&&x&&m[0]){int ok=1;for(int k=0;k<3;k++)ok&=(m[k+1]==x*m[k]%p); for(int k=0;k<2;k++)ok&=(s[k+1]*(k+3)%p==s[k]*(k+2)%p*x%p); if(ok&&s[0])T=1;}
  if(!T&&m[1]&&!m[2]&&!m[3]&&s[0]&&!s[1]&&!s[2])T=2; /* a1 */
  if(!T&&m[0]&&!m[1]&&!m[2]&&!m[3]&&s[0]&&!s[1]&&!s[2])T=3; /* a2 */
  if(!T&&!m[1]&&!m[2]&&m[3]&&x*m[0]%p==0&&!s[0]&&!s[1]&&s[2])T=4; /* b */
  if(!T){printf("VIOLATION of Lemma 3: m=%d %d %d %d s=%d %d %d\n",m[0],m[1],m[2],m[3],s[0],s[1],s[2]);show("");exit(1);}
  return T;}
static void poly(Sp*G,int a1,int a2,int a3,int a4){int v[8]={md(a1),md(a2),md(a3),md(a4)};add(G,v);}
static int typeG(int T){Sp F[5],N,M={0},G;test(5,F);ann(&F[4],&N);if(N.n!=2){printf("VIOLATION dim R_4(6)\n");exit(1);}
  M.m=4;for(int i=0;i<2;i++){int m[8]={0};moments(N.v[i],5,m);add(&M,m);}ann(&M,&G);
  Sp L[6];memset(L,0,sizeof L);for(int i=1;i<6;i++)L[i].m=4;int C=c[3],A=c[4];
  poly(&L[1],0,C*C,-2*C,1); /* t^2(t-c)^2 */  { /* t(t-c)(2t-c)(t-a): (t-c)(2t-c)=2t^2-3ct+c^2 */ poly(&L[1],-A*C%p*C,C*C+3*C*A,-3*C-2*A,2);} 
  poly(&L[2],0,0,1,0);poly(&L[2],0,0,0,1);poly(&L[3],0,1,0,0);poly(&L[3],0,0,1,0);
  poly(&L[4],0,1,0,0);poly(&L[4],0,0,1,0);poly(&L[4],0,0,0,1);poly(&L[5],1,0,0,0);poly(&L[5],0,1,0,0);poly(&L[5],0,0,1,0);
  int r=0; if(T==1){if(eq(&G,&L[1]))r=1;} else for(int i=2;i<6;i++)if(eq(&G,&L[i]))r=i;
  int allowed = (T==1&&r==1)||(T==2&&r==2)||(T==3&&(r==2||r==4))||(T==4&&(r==3||r==5));
  if(!allowed){printf("VIOLATION of Lemma 4: type %d G-type %d\n",T,r);show("");exit(1);}
  return r;}
static void stage(int i){ /* choose stage index i (0-based after stage 1) */
  Sp F[5];
  if(i==4&&0)return;
  if(i==5){int T=type5();int g=typeG(T);cnt6[T][g]++;n6++;if(!shown[T][g]){shown[T][g]=1;char b[64];sprintf(b,"example type %d G%d:",T,g);show(b);}return;}
  long N=1;for(int j=0;j<i;j++)N*=p;
  for(c[i]=0;c[i]<p;c[i]++)for(y[i]=0;y[i]<=(c[i]?1:0);y[i]++)for(long q=0;q<N;q++){long z=q;for(int j=0;j<i;j++){a[i][j]=z%p;z/=p;}
    if(!test(i+1,F))continue; if(i==1)n3++;if(i==2)n4++;if(i==3){n5++;cnt5[type5()]++;}
    stage(i+1);} }
int main(int ac,char**av){p=atoi(av[1]);for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
  c[0]=1;y[0]=1;stage(1);
  const char*nm[]={"?","G","a1","a2","b"};
  printf("p=%d: prefixes 3,4,5,6 stages: %ld %ld %ld %ld\n",p,n3,n4,n5,n6);
  for(int i=1;i<5;i++){printf("type %s: five-stage %ld; six-stage by G:",nm[i],cnt5[i]);for(int g=1;g<6;g++)printf(" G%d:%ld",g,cnt6[i][g]);printf("\n");}
  printf("no violation\n");return 0;}
