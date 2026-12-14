#include <flint/nmod.h>
// Discovery only. Fit det B / pilot leading row, with held-outs.
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <vector>
#include <cstdint>
constexpr int N=324,n=2709;
static unsigned coeff[55][N*N];
static ulong acc[N*N],xx[n+10],yy[n+10];
int main(int argc,char**argv){
 assert(argc==3);
 FILE*fp=fopen(argv[1],"r");assert(fp);
 int p,v,s,l,q;assert(fscanf(fp,"%d%d%d%d",&p,&v,&s,&l)==4&&(p==1000003||p==1000033)&&!v&&l==2);
 for(int i=0;i<s;i++)assert(fscanf(fp,"%d",&q)==1);
 for(int i=0;i<N;i++){
    int d;assert(fscanf(fp,"%d%d",&q,&d)==2&&d<=54);
    for(int j=0;j<=d;j++){
       for(int k=0;k<N;k++)assert(fscanf(fp,"%d",&q)==1);
       for(int k=0;k<N;k++)assert(fscanf(fp,"%u",&coeff[j][i*N+k])==1);
    }
 }
 fclose(fp);
 nmod_poly_t lead,g;nmod_poly_init(lead,p);nmod_poly_init(g,p);
 fp=fopen(argv[2],"rb");assert(fp);
 for(int j=0;j<=14757;j++){uint64_t t;assert(fread(&t,8,1,fp)==1);nmod_poly_set_coeff_ui(lead,j,t);}
 fclose(fp);
 nmod_mat_t A;nmod_mat_init(A,N,N,p);int r=0;
 for(int k=3;r<n+10;k++){
    ulong z=nmod_poly_evaluate_nmod(lead,k);if(!z)continue;
    ulong a=1;
    std::fill(acc,acc+N*N,0);
    for(int j=0;j<=54;j++){
       for(int i=0;i<N*N;i++)acc[i]+=coeff[j][i]*a;
       a=a*k%p;
    }
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)nmod_mat_entry(A,i,j)=acc[i*N+j]%p;
    xx[r]=k;yy[r++]=nmod_div(nmod_mat_det(A),z,lead->mod);
    if(r%500==0)fprintf(stderr,"%d %.1f\n",r,double(clock())/CLOCKS_PER_SEC);
 }
 nmod_poly_interpolate_nmod_vec_fast(g,xx,yy,n);
 for(int i=n;i<n+10;i++)assert(nmod_poly_evaluate_nmod(g,xx[i])==yy[i]);
 printf("finite %ld infinity %ld\n",nmod_poly_degree(g),n-1-nmod_poly_degree(g));
 nmod_poly_factor_t f;nmod_poly_factor_init(f);nmod_poly_factor_squarefree(f,g);
 for(int i=0;i<f->num;i++){
    printf("exponent %ld degree %ld ",f->exp[i],nmod_poly_degree(f->p+i));
    if(nmod_poly_degree(f->p+i)<60)nmod_poly_print_pretty(f->p+i,"k");puts("");
 }
 nmod_poly_factor_clear(f);nmod_poly_clear(g);nmod_poly_clear(lead);nmod_mat_clear(A);
}
