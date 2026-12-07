/* Exhaustive test of Lemmas A and B of SHARED.md over F_p (p >= 7).  cc -O2 -o openings_test openings_test.c; ./openings_test 7
   Enumerates six-stage data: c_2 = 1 (scaling), eta_1 = eta_2 = 1, eta_i in {0,1}, a_ij (2 <= j < i) and c_i free; column 1 is fixed by A eta = C eta
   and never acts on positive words.  Keeps the irreducible ones with dim F_2,F_3,F_4 = 1,2,3 on stages 2..6.
   Asserts: if S_3 is separated on the six stages, the opening has type (G) (Lemma A).  If it has type (G), F_5 is onto stages 2..6 (Lemma B). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int I;
static I p, inv[64];
static I a[7][7], c[7], eta[7];
/* pairs (vector on stages 2..n | coefficient of t^k), one level per word length; 2^(k-1) words of length k */
static I W[6][16][7], L[6][16];
static void words(I n, I kmax){
  for(I i=2;i<=n;i++) W[1][0][i]=c[i]*eta[i]%p; L[1][0]=1;
  for(I k=2;k<=kmax;k++) for(I q=0;q<(1<<(k-2));q++){
    I *v=W[k-1][q],*x=W[k][2*q],*y=W[k][2*q+1];
    for(I i=2;i<=n;i++){ I s=0; for(I j=2;j<i;j++) s+=a[i][j]*v[j]; x[i]=s%p; y[i]=c[i]*v[i]%p; }
    L[k][2*q]=L[k-1][q]*inv[k]%p; L[k][2*q+1]=L[k-1][q]; } }
static I rank(I (*M)[12], I r, I n){
  I k=0; for(I col=0;col<n&&k<r;col++){ I q=k; while(q<r&&!M[q][col])q++; if(q==r)continue;
    if(q!=k) for(I j=0;j<n;j++){I t=M[q][j];M[q][j]=M[k][j];M[k][j]=t;}
    I iv=inv[M[k][col]]; for(I i=k+1;i<r;i++) if(M[i][col]){ I f=M[i][col]*iv%p; for(I j=col;j<n;j++) M[i][j]=((M[i][j]-f*M[k][j])%p+p)%p; }
    k++; } return k; }
static I pw(I x,I k){I r=1;while(k--)r=r*x%p;return r;}
/* rank of F_d on stages 2..n (words must be current) */
static I dimF(I n,I d){ I M[64][12],r=0; memset(M,0,sizeof M);
  for(I k=2;k<=d;k++) for(I q=0;q<(1<<(k-1));q++){ for(I i=2;i<=n;i++) M[r][i-2]=((W[k][q][i]-L[k][q]*pw(c[i],k)%p*eta[i])%p+p)%p; r++; }
  return rank(M,r,n-1); }
static I dimE(I n,I d){ I M[64][12],r=0; memset(M,0,sizeof M);
  for(I k=1;k<=d;k++) for(I q=0;q<(1<<(k-1));q++){ for(I i=2;i<=n;i++) M[r][i-2]=W[k][q][i]; r++; } return rank(M,r,n-1); }
static I dimS(I n,I d){ I M[64][12],r=0; memset(M,0,sizeof M);
  for(I k=1;k<=d;k++) for(I q=0;q<(1<<(k-1));q++){ for(I i=2;i<=n;i++) M[r][i-2]=W[k][q][i]; M[r][n-1+k-1]=L[k][q]; r++; } return rank(M,r,n-1+d); }
int main(int argc,char**argv){
  p=atoi(argv[1]); for(I i=1;i<p;i++)for(I j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
  long n4=0,n5=0,n6=0,sep=0,G=0,Gsep=0;
  c[2]=1; eta[1]=eta[2]=1;
  for(eta[3]=0;eta[3]<2;eta[3]++)for(c[3]=0;c[3]<p;c[3]++)for(a[3][2]=0;a[3][2]<p;a[3][2]++){
   words(3,3); if(dimE(3,2)!=2) continue;
   for(eta[4]=0;eta[4]<2;eta[4]++)for(c[4]=0;c[4]<p;c[4]++)for(a[4][2]=0;a[4][2]<p;a[4][2]++)for(a[4][3]=0;a[4][3]<p;a[4][3]++){
    words(4,4); if(dimE(4,3)!=3||dimF(4,2)!=1||dimF(4,3)!=2) continue; n4++;
    for(eta[5]=0;eta[5]<2;eta[5]++)for(c[5]=0;c[5]<p;c[5]++)for(a[5][2]=0;a[5][2]<p;a[5][2]++)for(a[5][3]=0;a[5][3]<p;a[5][3]++)for(a[5][4]=0;a[5][4]<p;a[5][4]++){
     words(5,5); if(dimF(5,2)!=1||dimF(5,3)!=2||dimF(5,4)!=3||dimE(5,4)!=4) continue; n5++;
     for(eta[6]=0;eta[6]<2;eta[6]++)for(c[6]=0;c[6]<p;c[6]++)for(a[6][2]=0;a[6][2]<p;a[6][2]++)for(a[6][3]=0;a[6][3]<p;a[6][3]++)for(a[6][4]=0;a[6][4]<p;a[6][4]++)for(a[6][5]=0;a[6][5]<p;a[6][5]++){
      /* cheap first test: F_2 has one generator */
      words(6,5); if(dimF(6,2)!=1||dimF(6,3)!=2||dimF(6,4)!=3||dimE(6,5)!=5) continue; n6++;
      I s3 = dimS(6,3)==dimE(6,3);        /* no (0,P) in S_3 */
      /* type G: c4=c5!=0 and E_4 pairs restricted: u=evaluation.  u kills F_4 and c^k -> const c5^k: test that the row u has uC=c5u */
      I g=0; if(c[4]==c[5]&&c[5]){ /* u: solve u_5=1, u F_4=0 on 2..5 by brute force on (u2,u3,u4) */
        for(I x=0;x<p&&!g;x++)for(I y=0;y<p&&!g;y++)for(I z=0;z<p&&!g;z++){ I u[7]={0,0,x,y,z,1,0},ok=1;
          for(I k=2;k<=4&&ok;k++)for(I q=0;q<(1<<(k-1))&&ok;q++){ I t=0; for(I i=2;i<=5;i++) t+=u[i]*((W[k][q][i]-L[k][q]*pw(c[i],k)%p*eta[i])%p+p); if(t%p)ok=0; }
          if(ok){ I e=1; for(I i=2;i<=5;i++) if(u[i]*(c[i]-c[5])%p) e=0; I m1=0; for(I i=2;i<=5;i++) m1+=u[i]*c[i]*eta[i]; g=e&&(m1%p); } } }
      sep+=s3; G+=g; Gsep+=s3&&g;
      if(s3&&!g){ printf("LEMMA A FAILS\n"); return 1; }
      if(g&&dimF(6,5)!=5){ printf("LEMMA B FAILS\n"); return 1; }
     } } } }
  printf("F_%d: prefixes of 4: %ld, of 5: %ld, of 6: %ld; S_3 separated on six stages: %ld; type (G): %ld; both: %ld.  Lemmas A, B hold in all.\n",p,n4,n5,n6,sep,G,Gsep);
  return 0; }
