#include <flint/nmod.h>
// Modular discovery. Compute the elementary divisor lengths of the two blocks stacked.
#include <flint/nmod_mat.h>
#include <cassert>
#include <cstdio>
#include <vector>
#include <memory>
#include <ctime>
#include <cstdlib>
using namespace std;
const int N=324;
static ulong P;
struct Mat{
 nmod_mat_t z;
 Mat(int m,int n){nmod_mat_init(z,m,n,P);}
 ~Mat(){nmod_mat_clear(z);}
 ulong& operator()(int i,int j){return nmod_mat_entry(z,i,j);}
};
static unsigned data9[55][N][N*2];static int deg[N];
static void run(int a,int b,int U,int generic){
 int m=generic?N:2*N;
 vector<unique_ptr<Mat>> v;
 for(int j=0;j<=U;j++)v.push_back(make_unique<Mat>(m,N));
 nmod_t mod;nmod_init(&mod,P);ulong x=b?nmod_div(a,b,mod):0;
 ulong powers[55]={1},bin[55][55]={};
 for(int i=1;i<=54;i++)powers[i]=nmod_mul(powers[i-1],x,mod);
 for(int i=0;i<=54;i++){
    bin[i][0]=1;for(int j=1;j<=i;j++)bin[i][j]=nmod_add(bin[i-1][j-1],bin[i-1][j],mod);
 }
 for(int l=0;l<=U;l++)for(int i=0;i<N;i++){
    ulong t[2*N]={};
    for(int j=l;j<=deg[i];j++){
       ulong f=b?bin[j][l]*powers[j-l]%P:(j==l);
       if(!f)continue;
       auto r=data9[b?j:deg[i]-j][i];
       for(int q=0;q<2*N;q++)t[q]+=f*r[q];
    }
    for(int j=0;j<N;j++){
       (*v[l])(i,j)=(t[j]+generic*(t[j+N]%P))%P;
       if(!generic)(*v[l])(i+N,j)=t[j+N]%P;
    }
 }
 printf("%d/%d %s",a,b,generic?"combo":"stack");
 int sum=0;
 for(int l=0;l<=U;l++){
    Mat K(N,N);int d=nmod_mat_nullspace(K.z,v[0]->z);
    printf(" %d",d);fflush(stdout);
    if(!d)break;
    int nonzero=0,other=0;vector<int> idx;
    for(int j=0;j<d;j++){
       int top=N-1;
       while(!K(top,j))top--;
       assert(K(top,j)==1);idx.push_back(top);
       for(int i=0;i<top;i++)if(K(i,j)){nonzero++;if(K(i,j)>50&&K(i,j)<P-50)other++;}
    }
    printf("(%d/%d)",other,nonzero);sum+=d;
    if(l==U){printf("+");break;}
    nmod_mat_t sub;nmod_mat_window_init(sub,K.z,0,0,N,d);
    Mat C(m,d);
    for(int h=0;h<U-l;h++){
       nmod_mat_mul(C.z,v[h+1]->z,sub);
       for(int j=0;j<d;j++)for(int i=0;i<m;i++)(*v[h])(i,idx[j])=C(i,j);
    }
    nmod_mat_window_clear(sub);
 }
 printf(" sum %d CPU %.2f\n",sum,double(clock())/CLOCKS_PER_SEC);fflush(stdout);
}
int main(int argc,char**argv){
 assert(argc==5&&atoi(argv[4])>=0&&atoi(argv[4])<=54);
 FILE*fp=fopen(argv[1],"r");assert(fp);
 int v,s,l,q;assert(fscanf(fp,"%lu%d%d%d",&P,&v,&s,&l)==4&&!v&&l==2&&P<5000000);
 for(int i=0;i<s;i++)assert(fscanf(fp,"%d",&q)==1);
 for(int i=0;i<N;i++){
   assert(fscanf(fp,"%d%d",&q,deg+i)==2&&deg[i]<=54);
   for(int j=0;j<=deg[i];j++)for(auto&u:data9[j][i])assert(fscanf(fp,"%u",&u)==1&&u<P);
 }
 fclose(fp);
 for(int c:{0,17})run(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),c);
}
