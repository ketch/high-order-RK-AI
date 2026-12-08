// columns.cpp: exhaustive search for counterexamples to the column arguments, on blocks of N stages over F_P. Own code.
// A strictly lower triangular, C diagonal, all matrices and nodes; columns vanish before the block. Z = A^2-CA+AC.
// TEST 1 ([16b], Lemma 3, a1 != 0): Zx = ZCx = ZAx = 0 and C(C-z)x+(b0+b1 C)Ax+g A^2x = 0, z, b0 != 0.  Claim: A^2x = 0.
// TEST 2 (growth9b, Sections 3 and 4.1):  Zx = ZCx = 0, same relation, b(0), b(z) != 0.                   Claim: Ax = 0.
// TEST 3 (growth9b, 2.2):  Y = (Y1,Y2): C Y1+(G AY)_1 = 0, (C-X)Y2+(G AY)_2 = 0, X != 0, ZY = 0, G11 and G22 != 0.   Claim: AY = 0.
// TEST 4 (growth9, Lemma 3 (b)):  the same with G11 != 0, G22 = 0, ZY = ZAY = 0.                          Claim: A^2Y = 0.
// DROP (controls): test 1: 1 drops ZCx = 0, 2 drops ZAx = 0, 4 allows b0 = 0;  test 2: 1 drops ZCx = 0, 4 allows b(z) = 0;
//                  test 3: 1 drops ZY = 0, 4 allows G22 = 0;  test 4: 2 drops ZAY = 0, 4 allows G11 = 0.
// usage: columns P N TEST DROP
#include <cstdio>
#include <cstdlib>
#include <ctime>
int P,N,T,D; const int M=6; int c[M],a[M][M]; int n2; // number of columns (1 or 2)
int x[2][M],Ax[2][M],AAx[2][M],ACx[2][M]; int z,b0,b1,g,G[2][2]; long long models=0,starts=0,viol=0; bool shown=false; bool cut=false;
static inline int md(int v){v%=P;return v<0?v+P:v;}
static void rec(int i,bool A1,bool A2){
  if(cut)return; if(i==N){models++;if(A1)starts++;bool bad=(T==1||T==4)?A2:A1;if(bad){viol++;if(!shown){shown=true;printf("  example: nodes");for(int s=0;s<N;s++)printf(" %d",c[s]);printf("  x");for(int s=0;s<N;s++)printf(" %d",x[0][s]);if(n2==2){printf(" | ");for(int s=0;s<N;s++)printf(" %d",x[1][s]);}printf("  A");for(int s=1;s<N;s++){printf(" [");for(int j=0;j<s;j++)printf("%d%s",a[s][j],j<s-1?",":"]");}printf("  z=%d b0=%d b1=%d g=%d\n",z,b0,b1,g);}}return;}
  if(clock()/(double)CLOCKS_PER_SEC>50){cut=true;return;}
  int q=1;for(int j=0;j<i;j++)q*=P;
  for(int r=0;r<q;r++){int t=r;for(int j=0;j<i;j++){a[i][j]=t%P;t/=P;}
    int S[2][8];for(int k=0;k<n2;k++){int s0=0,s1=0,s2=0,s3=0,s4=0,s5=0,s6=0;for(int j=0;j<i;j++){int f=a[i][j];if(!f)continue;s0+=f*x[k][j];s1+=f*c[j]*x[k][j];s2+=f*(c[j]*c[j]%P)*x[k][j];s3+=f*Ax[k][j];s4+=f*c[j]*Ax[k][j];s5+=f*AAx[k][j];s6+=f*ACx[k][j];}
      S[k][0]=s0%P;S[k][1]=s1%P;S[k][2]=s2%P;S[k][3]=s3%P;S[k][4]=s4%P;S[k][5]=s5%P;S[k][6]=s6%P;}
    // S: Ax, ACx, AC^2x, A^2x, ACAx, A^3x, A^2Cx at stage i
    for(int h=0;h<P;h++){bool ok=true;
      for(int k=0;k<n2&&ok;k++){
        bool needZ=!(T==3&&(D&1)); if(needZ&&md(S[k][3]-h*S[k][0]+S[k][1]))ok=false;
        if((T==1||T==2)&&!(D&1)&&md(S[k][6]-h*S[k][1]+S[k][2]))ok=false;
        if((T==1||T==4)&&!(D&2)&&md(S[k][5]-h*S[k][3]+S[k][4]))ok=false;}
      if(!ok)continue; c[i]=h;
      int lo=0,hi=n2==2?P*P:P;
      for(int v=lo;v<hi;v++){x[0][i]=v%P;if(n2==2)x[1][i]=v/P;
        if(n2==1){if(md(h*(h-z)%P*x[0][i]+(b0+b1*h)%P*S[0][0]+g*S[0][3]))continue;}
        else{if(md(h*x[0][i]+G[0][0]*S[0][0]+G[0][1]*S[1][0]))continue;if(md((h-z)*x[1][i]+G[1][0]*S[0][0]+G[1][1]*S[1][0]))continue;}
        bool s1=A1,s2=A2;for(int k=0;k<n2;k++){Ax[k][i]=S[k][0];AAx[k][i]=S[k][3];ACx[k][i]=S[k][1];s1|=S[k][0]!=0;s2|=S[k][3]!=0;}
        rec(i+1,s1,s2);}}}}
int main(int ac,char**av){P=atoi(av[1]);N=atoi(av[2]);T=atoi(av[3]);D=atoi(av[4]);n2=T>=3?2:1;
  if(n2==1){for(z=1;z<P;z++)for(b0=(D&4)&&T==1?0:1;b0<P;b0++)for(b1=0;b1<P;b1++)for(g=0;g<P;g++){if(T==2&&!(D&4)&&(b0+b1*z)%P==0)continue;rec(0,false,false);}}
  else for(z=1;z<P;z++)for(int u=0;u<P*P*P*P;u++){int t=u;G[0][0]=t%P;t/=P;G[0][1]=t%P;t/=P;G[1][0]=t%P;t/=P;G[1][1]=t%P;
    if(G[0][0]==0&&!(T==4&&(D&4)))continue; if(T==3&&G[1][1]==0&&!(D&4))continue; if(T==4&&G[1][1]!=0)continue; rec(0,false,false);}
  printf("test %d P=%d N=%d dropped=%d%s: models %lld, with Ax != 0 %lld, violations of the claim %lld\n",T,P,N,D,cut?" (time limit)":" (all)",models,starts,viol);}
