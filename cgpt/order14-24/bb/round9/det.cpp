// Deterministic integer determinant content test. No lifting of the determinant.
// Normal case: one modulus and one Y at a time. Compile with -DNN=4 for controls.
#include "arith.hpp"
#include <flint/nmod.h>
#include <flint/nmod_poly_factor.h>
#include <flint/fmpz_vec.h>
#ifndef NN
#define NN 324
#endif
using namespace std;
constexpr int N=NN, E=N==324?54:3, low=N==324?31:1, H=N*E-low;
constexpr int target=N==324?2352:1,inf=N==324?356:1;
static unsigned block[E+1][N*N];
static int de(int i){return i<low?E-1:E;}
static ulong prime;
static nmod_t field;
static unsigned loadRows(const char*dir,int Y){
 unsigned bits=0;
 fmpz *r=_fmpz_vec_init(N);fmpz_t u,s;fmpz_init(u);fmpz_init(s);
 for(int i=0;i<N;i++){
    FILE*fp=fopen(path(dir,i).c_str(),"r");assert(fp);
    int pos,d;assert(fscanf(fp,"%d%d",&pos,&d)==2&&d==de(i));
    fmpz_zero(s);
    for(int j=0;j<=d;j++){
       for(int k=0;k<N;k++)assert(fmpz_fread(fp,r+k)>0);
       for(int k=0;k<N;k++){
         assert(fmpz_fread(fp,u)>0);fmpz_submul_ui(r+k,u,Y);
         block[j][i*N+k]=fmpz_fdiv_ui(r+k,prime);
         fmpz_abs(u,r+k);fmpz_add(s,s,u);
       }
    }
    bits+=fmpz_bits(s);
    int extra;assert(fscanf(fp,"%d",&extra)==EOF);fclose(fp);
 }
 fmpz_clear(u);fmpz_clear(s);_fmpz_vec_clear(r,N);return bits;
}
static void modRows(const char*file,int Y){
 FILE*fp=fopen(file,"r");assert(fp);int v,l,j,t;ulong p;
 assert(fscanf(fp,"%lu%d%d%d",&p,&v,&j,&l)==4&&p==prime&&!v&&l==2);
 for(int i=0;i<j;i++)assert(fscanf(fp,"%d",&t)==1);
 for(int i=0;i<N;i++){
   int d;assert(fscanf(fp,"%d%d",&t,&d)==2&&d==de(i));
   for(int h=0;h<=d;h++){
     for(int k=0;k<N;k++)assert(fscanf(fp,"%u",&block[h][i*N+k])==1);
     for(int k=0;k<N;k++){
        unsigned q;assert(fscanf(fp,"%u",&q)==1&&q<prime);
        auto&z=block[h][i*N+k];assert(z<prime);
        z=Y<0?q:nmod_sub(z,Y*q%prime,field);
     }
   }
 }
 fclose(fp);
}
static ulong det(ulong x){
 // prime < 2^28 ensures (E+1)*(p-1)^2 fits in a word.
 static ulong a[N*N];fill(a,a+N*N,0ul);
 ulong b=1;for(int j=0;j<=E;j++){
    for(int k=0;k<N*N;k++)a[k]+=b*block[j][k];
    b=b*x%prime;
 }
 nmod_mat_t M;nmod_mat_init(M,N,N,prime);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)nmod_mat_entry(M,i,j)=a[i*N+j]%prime;
 ulong d=nmod_mat_det(M);nmod_mat_clear(M);return d;
}
static void poly(nmod_poly_t f){
 vector<ulong>x(H+3),y(H+3);
 for(int i=0;i<=H+2;i++){x[i]=i;y[i]=det(i);}
 nmod_poly_interpolate_nmod_vec_fast(f,x.data(),y.data(),H+1);
 for(int i=H+1;i<=H+2;i++)assert(nmod_poly_evaluate_nmod(f,i)==y[i]);
}
static unsigned test(nmod_poly_t f,const char*file){
 // A length-prefixed coefficient list in FLINT length-first format per
 // positive exponent. The list includes only finite factors.
 assert(nmod_poly_degree(f)<=H-inf);
 FILE*fp=fopen(file,"r");assert(fp);
 int n;assert(fscanf(fp,"%d",&n)==1&&n>0);int deg=0;
 nmod_poly_t a,r,g,t;nmod_poly_init(a,prime);nmod_poly_init(r,prime);
 nmod_poly_init(g,prime);nmod_poly_init(t,prime);nmod_poly_one(g);
 fmpz_poly_t F;fmpz_poly_init(F);unsigned extra=0;
 fmpz_t l;fmpz_init(l);
 for(int i=0;i<n;i++){
   int e;assert(fscanf(fp,"%d",&e)==1&&e>0&&fmpz_poly_fread(fp,F)>0&&F->length>1);
   fmpz_poly_get_nmod_poly(a,F);assert(a->length==F->length);
   // Pseudo-division multiplies the l1 norm by at most ||G||_1 per step.
   fmpz_zero(l);for(int j=0;j<F->length;j++){
       if(fmpz_sgn(F->coeffs+j)<0)fmpz_sub(l,l,F->coeffs+j);else fmpz_add(l,l,F->coeffs+j);
   }
   int d=e*(F->length-1);assert(d<=H);
   extra=max(extra,unsigned((H-d+1)*e*fmpz_clog_ui(l,2)));
   nmod_poly_gcd(t,g,a);assert(t->length==1);
   nmod_poly_mul(g,g,a);
   nmod_poly_pow(t,a,e);nmod_poly_rem(r,f,t);assert(!r->length);deg+=d;
 }
 assert(deg==target);fclose(fp);
 fmpz_clear(l);fmpz_poly_clear(F);nmod_poly_clear(a);nmod_poly_clear(r);nmod_poly_clear(t);nmod_poly_clear(g);return extra;
}
int main(int argc,char**argv){
 assert(argc>=5);string mode=argv[1];prime=strtoul(argv[3],nullptr,10);
 assert(prime>H+4&&n_is_prime(prime)&&prime<(1u<<28));nmod_init(&field,prime);
 int Y=atoi(argv[4]);assert(Y>=0&&Y<=N);
 nmod_poly_t f;nmod_poly_init(f,prime);
 if(mode=="proof"){
   assert(argc==6);unsigned b=loadRows(argv[2],Y);poly(f);
   unsigned e=test(f,argv[5]);printf("PASS %lu %d %u %u\n",prime,Y,b,e);
 }else if(mode=="rank"){
   // Load twice so that we need store only N columns.
   loadRows(argv[2],0);vector<ulong>v(N*N);
   for(int j=0;j<N*N;j++)for(int i=E;i>=0;i--)v[j]=(v[j]*Y+block[i][j])%prime;
   loadRows(argv[2],1);
   nmod_mat_t M;nmod_mat_init(M,N,N,prime);
   for(int j=0;j<N*N;j++){
     ulong z=0;for(int i=E;i>=0;i--)z=(z*Y+block[i][j])%prime;
     nmod_mat_entry(M,j/N,j%N)=nmod_sub(v[j],z,field);
   }
   assert(nmod_mat_det(M));nmod_mat_clear(M);puts("nonzero det B");
 }else if(mode=="time"){
   assert(argc==6);modRows(argv[2],Y);int count=atoi(argv[5]);assert(count>0&&count<=H+1);
   clock_t c=clock();ulong z=0;for(int i=0;i<count;i++)z+=det(i);
   printf("%d det, checksum %lu, projected one slice %.1f CPU s\n",count,z,(H+3.)/count*(clock()-c)/CLOCKS_PER_SEC);
 }else{
   assert(mode=="discover");
   modRows(argv[2],-1);poly(f);
   nmod_poly_t h;nmod_poly_init(h,prime);
   modRows(argv[2],Y);poly(h);nmod_poly_gcd(f,f,h);
   assert(nmod_poly_degree(f)==target);
   nmod_poly_factor_t r;nmod_poly_factor_init(r);nmod_poly_factor_squarefree(r,f);
   printf("%lu %ld\n",prime,r->num);
   for(int i=0;i<r->num;i++){
      printf("%ld %ld",r->exp[i],r->p[i].length);
      for(int j=0;j<r->p[i].length;j++)printf(" %lu",r->p[i].coeffs[j]);puts("");
   }
   nmod_poly_factor_clear(r);nmod_poly_clear(h);
 }
 nmod_poly_clear(f);progress("determinants");
}
