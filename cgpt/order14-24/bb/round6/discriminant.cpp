// Exact Res_D(C,C_D) via CRT with an a priori coefficient bound.
// Input is the first table of round5/export.py. One thread.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <ctime>
using u=uint32_t;using w=uint64_t;
constexpr int N=16384, B=256, A=90, D=54, R=A*(2*D-1);
static u p,m,one,tw[N],rev[N];
static u add(u a,u b){u t=a+b;return t>=p?t-p:t;}
static u sub(u a,u b){u t=a+p-b;return t>=p?t-p:t;}
static u mul(u a,u b){w x=w(a)*b;u y=u(x)*m;u z=(x+w(y)*p)>>32;return z>=p?z-p:z;}
static u to(u a){return (w(a)<<32)%p;}
static u power(u a,u b){u z=one;for(;b;b>>=1,a=mul(a,a))if(b&1)z=mul(z,a);return z;}
static void roots(int sign){
 u z=to(2);for(int i=2;;i++){z=power(to(i),(p-1)/N);if(power(z,N/2)!=one)break;}
 if(sign<0)z=power(z,N-1);
 assert(power(z,N)==one && power(z,N/2)==p-one);
 for(int h=1;h<N;h*=2){
  u t=one,v=power(z,N/(2*h));
  for(int j=0;j<h;j++,t=mul(t,v))tw[h+j]=t;
 }
}
static void transform(u *f){
 for(int i=0;i<N;i++)if(rev[i]>i)std::swap(f[i],f[rev[i]]);
 for(int h=1;h<N;h*=2)for(int i=0;i<N;i+=2*h)
  for(int j=0;j<h;j++){u x=f[i+j],y=mul(f[i+j+h],tw[h+j]);f[i+j]=add(x,y);f[i+j+h]=sub(x,y);}
}
static fmpz C[D+1][A+1];
static u F[D+1][N],Y[N];
// Return false if any division on this batch drops degree.
static bool batch(int offset){
 u a[D+1][B],b[D+1][B],v[B],inv[B],q[B],r[B];u (*f)[B]=a,(*g)[B]=b;
 for(int j=0;j<=D;j++)for(int i=0;i<B;i++){
  f[j][i]=F[j][offset+i];
  if(j)g[j-1][i]=mul(f[j][i],to(j));
 }
 for(int i=0;i<B;i++)v[i]=one;
 for(int j=D;j>1;j--){
  u t=one;
  for(int i=0;i<B;i++){inv[i]=t;t=mul(t,g[j-1][i]);}
  if(!t)return false;
  t=power(t,p-2);
  for(int i=B;i-->0;){inv[i]=mul(t,inv[i]);t=mul(t,g[j-1][i]);}
  for(int i=0;i<B;i++){
   v[i]=mul(v[i],g[j-1][i]);
   q[i]=mul(f[j][i],inv[i]);r[i]=mul(sub(f[j-1][i],mul(q[i],g[j-2][i])),inv[i]);
  }
  for(int k=0;k<j-1;k++)for(int i=0;i<B;i++)
   f[k][i]=sub(f[k][i],add(mul(r[i],g[k][i]),k?mul(q[i],g[k-1][i]):0));
  std::swap(f,g);
 }
 for(int i=0;i<B;i++)Y[offset+i]=mul(mul(v[i],v[i]),g[0][i]);
 return true;
}
static u direct(int k){
 nmod_poly_t f,g;nmod_poly_init(f,p);nmod_poly_init(g,p);
 for(int j=0;j<=D;j++)nmod_poly_set_coeff_ui(f,j,mul(F[j][k],1));
 nmod_poly_derivative(g,f);
 u ans=nmod_poly_degree(f)==D?to(nmod_poly_resultant(f,g)):0;
 nmod_poly_clear(f);nmod_poly_clear(g);return ans;
}
static void residue(u *out){
 m=1;for(int i=0;i<5;i++)m*=2-m*p;m=-m;assert(m*p==u(-1));one=to(1);roots(1);
 for(int j=0;j<=D;j++){
  for(int i=0;i<=A;i++)F[j][i]=to(fmpz_fdiv_ui(&C[j][i],p));
  std::fill(F[j]+A+1,F[j]+N,0);transform(F[j]);
 }
 for(int i=0;i<N;i+=B)if(!batch(i))for(int l=i;l<i+B;l++)Y[l]=direct(l);
 for(int i:{0,1,9,2031,7803,N-1})assert(Y[i]==direct(i));
 roots(-1);transform(Y);
 u inv=mul(power(to(N),p-2),1);
 for(int j=0;j<=R;j++)out[j]=mul(Y[j],inv);
 for(int j=R+1;j<N;j++)assert(!Y[j]);
}
int main(int argc,char**argv){
 assert(argc==5);
 for(int i=1;i<N;i++)rev[i]=rev[i/2]/2+(i%2)*(N/2);
 FILE *in=fopen(argv[1],"r");assert(in);
 fmpz_t a,b,z,M;for(auto x:{a,b,z,M})fmpz_init(x);
 int n;assert(fscanf(in,"%d",&n)==1);
 for(int k=0;k<n;k++){
  int i,j;assert(fscanf(in,"%d%d",&i,&j)==2&&i>=0&&j>=0&&i<=A&&j<=D);
  assert(fmpz_fread(in,z)>0&&fmpz_fread(in,M)>0&&fmpz_is_one(M));
  assert(fmpz_is_zero(&C[j][i]));fmpz_set(&C[j][i],z);fmpz_abs(z,z);
  fmpz_add(a,a,z);fmpz_addmul_ui(b,z,j);
 }
 fclose(in);
 fmpz_pow_ui(a,a,D-1);fmpz_pow_ui(b,b,D);fmpz_mul(a,a,b);fmpz_mul_ui(a,a,2);
 fmpz_one(M);
 std::vector<ulong> primes;
 for(ulong r=(1u<<31)-N+1;fmpz_cmp(M,a)<=0;r-=N){
  assert(r>1u<<29);
  if(n_is_prime(r)){primes.push_back(r);fmpz_mul_ui(M,M,r);}
 }
 const int count=primes.size(),lo=atoi(argv[3]),hi=std::min(atoi(argv[4]),count);
 printf("bound for twice max |coefficient| %lu bits, %d primes, product %lu bits\n",fmpz_bits(a),count,fmpz_bits(M));fflush(stdout);
 if(lo>=0){
   FILE* out=fopen(argv[2],"wb");assert(out);u buf[R+1];
   for(int i=lo;i<hi;i++){
    p=primes[i];residue(buf);assert(fwrite(&p,sizeof(u),1,out)==1&&fwrite(buf,sizeof(u),R+1,out)==R+1);
   }
   fclose(out);printf("residues [%d,%d) %.2f s\n",lo,hi,double(clock())/CLOCKS_PER_SEC);return 0;
 }
 FILE *src=fopen(argv[2],"rb");assert(src);
 std::vector<u> rows((R+1)*count);
 for(int i=0;i<count;i++){
   assert(fread(&p,sizeof(u),1,src)==1&&p==primes[i]);
   assert(fread(&rows[(R+1)*i],sizeof(u),R+1,src)==R+1);
 }
 assert(fgetc(src)==EOF);fclose(src);
 fmpz_comb_t com;fmpz_comb_temp_t tmp;fmpz_comb_init(com,primes.data(),count);fmpz_comb_temp_init(tmp,com);
 fmpz_poly_t result;fmpz_poly_init(result);std::vector<ulong> col(count);
 for(int j=0;j<=R;j++){
  for(int k=0;k<count;k++)col[k]=rows[(R+1)*k+j];
  fmpz_multi_CRT_ui(z,col.data(),com,tmp,1);
  fmpz_poly_set_coeff_fmpz(result,j,z);
 }
 fmpz_poly_primitive_part(result,result);
 printf("primitive resultant degree %ld max bits %ld\n",fmpz_poly_degree(result),fmpz_poly_max_bits(result));
 FILE* out=fopen(argv[4],"w");assert(out);fmpz_poly_fprint(out,result);fclose(out);
}
