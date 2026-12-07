/* Exhaustive test over F_P, from the definitions, of the prefix lemma (4) and of the moment alternatives (Step 4) of order8/PROOF.md, with any shift mu.
   Opening datum on n stages: A strictly lower triangular, C diagonal, eta_1 = 1, (mu+1) A eta = C eta. Diagonal changes of basis give eta_i in {0,1}; irreducibility of the
   first two stages forces eta_2 = 1, c_2 != 0, and scaling (A,C) gives c_2 = 1.  All remaining entries are enumerated; no other normalization or pruning (except irreducibility).
   F_k is computed from its definition: span of w eta - coef(w) C^|w| eta over ALL words |w| <= k, where w^ 1 = coef(w) x^|w| (the monomials are independent).
   Tests for every irreducible datum on n stages:
     (4a) no nonzero row on 2..r kills F_r, r = 2..n (r <= P-1-mu);  (4b) rows on 2..r killing F_{r-1}: dimension <= 1, entry r nonzero;
     (alt) n = q+1: a nonzero row killing F_q has type (o),(i),(ii) or (iii) (with c_q = c_{q+1} != 0, uC = cu on stages 2..).
   mode 0: diagonal C.  mode 1: C has a free entry at (n,n-1) (control: alternatives must fail).  mode 2: irreducibility not required (control: (4a) must fail).
   q = 5 (n = 6): every 5-stage irreducible datum with a nonzero row on 2..5 killing F_4 is extended by all sixth stages (if there is no such row, no sixth stage gives a nonzero row killing F_5: CHECK_ORDER8.md, Lemma 6(c));
   'stride' > 1 takes every stride-th 5-stage datum.
   usage: ./openings P mu q mode [stride] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 6
#define BAD(s) do{puts(s);exit(1);}while(0)
static int P,mu,q,mode,inv[64],A[N][N],C[N][N],eta[N]; static long stride=1,seen,nirr,nrow,f4a,f4b,ty[6],ext,g3;
static int rank_red(int M[][N],int m,int lo,int hi,int*pc){ int r=0; for(int c=lo;c<hi&&r<m;c++){int p=r;while(p<m&&!M[p][c])p++; if(p==m)continue; if(p!=r)for(int j=lo;j<hi;j++){int t=M[p][j];M[p][j]=M[r][j];M[r][j]=t;}
   int f=inv[M[r][c]]; for(int j=c;j<hi;j++)M[r][j]=M[r][j]*f%P; for(int i=0;i<m;i++)if(i!=r&&M[i][c]){int g=P-M[i][c];for(int j=c;j<hi;j++)M[i][j]=(M[i][j]+g*M[r][j])%P;} pc[r++]=c;} return r;}
/* word vectors of length k on n stages: W[k][idx], coef Q[k][idx] */
static int W[N+1][1<<(N-1)][N],Qc[N+1][1<<(N-1)],nw[N+1]; /* lengths 0..N */
static void words(int n,int K){ for(int i=0;i<n;i++)W[0][0][i]=eta[i]; Qc[0][0]=1; nw[0]=1;
  for(int k=1;k<=K;k++){nw[k]=0; for(int a=0;a<nw[k-1];a++)for(int l=0;l<2;l++){int*v=W[k-1][a],*o=W[k][nw[k]]; for(int i=0;i<n;i++){int s=0; if(l)for(int j=0;j<i;j++)s+=A[i][j]*v[j]; else for(int j=0;j<=i;j++)s+=C[i][j]*v[j]; o[i]=s%P;}
     Qc[k][nw[k]++]=l?Qc[k-1][a]*inv[(mu+k)%P]%P:Qc[k-1][a]; if(k==1&&l){for(int i=0;i<n;i++)if((W[1][0][i]*inv[(mu+1)%P]-o[i])%P)BAD("A eta"); nw[1]=1;} } } }   /* A eta is a multiple of C eta: keep one */
static int rowsK(int k,int r,int R[][N]){ /* rows on stages 2..r (index 1..r-1) killing F_k */ static int M[128][N]; int m=0,pc[N];
  for(int j=2;j<=k;j++){int*pw=W[j][0]; for(int a=1;a<nw[j];a++){for(int i=1;i<r;i++)M[m][i]=(W[j][a][i]+(P-Qc[j][a])*pw[i])%P; m++;}}
  int d=rank_red(M,m,1,r,pc),n=0; for(int c=1;c<r;c++){int is=0;for(int i=0;i<d;i++)is|=pc[i]==c; if(is)continue; memset(R[n],0,sizeof(int)*N); R[n][c]=1; for(int i=0;i<d;i++)R[n][pc[i]]=(P-M[i][c])%P; n++;} return n;}
static int irred(int n){ static int M[128][N]; int m=0,pc[N]; for(int k=1;k<n;k++)for(int a=0;a<nw[k];a++)memcpy(M[m++],W[k][a],sizeof(int)*N); return rank_red(M,m,1,n,pc)==n-1;}
static void leaf(int n){ seen++; int K=n<P-1-mu?n:P-1-mu; words(n,K); int ir=irred(n); if(mode!=2&&!ir)return; nirr++; int R[N][N];
  for(int r=2;r<=n;r++){ if(r<=K&&rowsK(r,r,R))f4a++; int d=rowsK(r-1,r,R); if(d>1||(d==1&&!R[0][r-1]))f4b++; }
  if(n!=q+1||mode==2)return; int d=rowsK(q,n,R); if(d!=1)return; nrow++; int*u=R[0],M[N+1]; for(int k=1;k<=q;k++){int s=0;for(int i=1;i<n;i++)s+=u[i]*W[k][0][i]; M[k]=s%P;}
  int o=1,a=1,b=1,g=1,c=C[n-1][n-1]; for(int k=2;k<=q;k++){if(M[k])o=0; if(k>2&&M[k])a=0; if(k<q&&M[k])b=0;} for(int k=1;k<q;k++)if((M[k+1]+(P-c)*M[k])%P)g=0; if(!c||C[n-2][n-2]!=c)g=0;
  if(g&&mode==0)for(int i=1;i<n;i++)if(u[i]&&C[i][i]!=c)BAD("uC != cu in type (iii)");
  ty[o?0:a?1:b?2:g?3:4]++; }
static void fill(int i,int n,void(*f)(int)){ /* choose stage i (0-based) */ if(i==n){f(n);return;} int m=1;for(int j=1;j<i;j++)m*=P; int sub=(mode==1&&i==q)?P:1;
  for(int e=0;e<2;e++)for(int c=0;c<P;c++)for(int s=0;s<sub;s++)for(int x=0;x<m;x++){ eta[i]=e; memset(C[i],0,sizeof C[i]); memset(A[i],0,sizeof A[i]); C[i][i]=c; if(sub>1)C[i][i-1]=s;
    int y=x,t=0; for(int j=1;j<i;j++){A[i][j]=y%P;y/=P;t+=A[i][j]*eta[j];} int ce=(c*e+(sub>1?s*eta[i-1]:0))%P*inv[(mu+1)%P]; A[i][0]=((ce-t)%P+P)%P; fill(i+1,n,f);} }
static void ext6(int n){ words(5,4); if(!irred(5))return; int R[N][N]; if(!rowsK(4,5,R))return; if(g3++%stride)return; ext++; int sA[N][N],sC[N][N],se[N]; memcpy(sA,A,sizeof A);memcpy(sC,C,sizeof C);memcpy(se,eta,sizeof eta); fill(5,6,leaf); memcpy(A,sA,sizeof A);memcpy(C,sC,sizeof C);memcpy(eta,se,sizeof eta); (void)n;}
int main(int ac,char**av){ P=atoi(av[1]);mu=atoi(av[2]);q=atoi(av[3]);mode=atoi(av[4]); if(ac>5)stride=atol(av[5]); if(P<=mu+q||P>60)BAD("P"); for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
  eta[0]=1; eta[1]=1; C[1][1]=1; A[1][0]=inv[(mu+1)%P]; if(q<=4)fill(2,q+1,leaf); else fill(2,5,ext6);
  printf("P=%d mu=%d q=%d mode=%d stride=%ld%s: data %ld, tested %ld; violations of (4a) %ld, (4b) %ld; with a row killing F_q: %ld = (o) %ld + (i) %ld + (ii) %ld + (iii) %ld + outside %ld",P,mu,q,mode,stride,"",seen,nirr,f4a,f4b,nrow,ty[0],ty[1],ty[2],ty[3],ty[4]); if(q==5)printf("; 5-stage data with a row: %ld, extended %ld",g3,ext); puts("");
  if(mode==0&&(f4a||f4b||(q>=4&&ty[4])||(q>=5&&ty[3])))BAD("CLAIM VIOLATED"); if(mode==1&&!ty[4])BAD("control did not fail"); if(mode==2&&!f4a)BAD("control did not fail"); return 0; }
