#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_vec.h>
#include <cstdio>
#include <cassert>
#include <algorithm>
// Input per equation: sparse integer terms in c,D,a. Keep fixed degrees in D.
static fmpz_poly_t arr[2][10][8];
int main(){
 const int degree[2]={6,9}, N=13*9+18*6+1;
 fmpz_t f,tmp;fmpz_init(f);fmpz_init(tmp);
 for(int z=0;z<2;z++){
    int n;assert(scanf("%d",&n)==1);
    while(n--){
       int i,j,l;assert(scanf("%d%d%d",&i,&j,&l)==3&&fmpz_fread(stdin,f)>0);
       assert(i<=6+z&&j<=degree[z]&&l<=13+5*z);
       fmpz_poly_set_coeff_fmpz(arr[z][j][i],l,f);
    }
 }
 auto x=_fmpz_vec_init(N),y=_fmpz_vec_init(N);
 fmpz_poly_t g,r,b[2][10],v[2];
 fmpz_poly_init(g);fmpz_poly_init(r);
 for(int z=0;z<2;z++){
    fmpz_poly_init(v[z]);
    for(int j=0;j<=degree[z];j++)fmpz_poly_init(b[z][j]);
 }
 int m=-1;
 for(int c=1;c<=97;c++){
    for(int z=0;z<2;z++)for(int j=0;j<=degree[z];j++){
       fmpz_poly_zero(b[z][j]);
       for(int i=6+z;i>=0;i--){
          fmpz_poly_scalar_mul_si(b[z][j],b[z][j],c);
          fmpz_poly_add(b[z][j],b[z][j],arr[z][j][i]);
       }
    }
    for(int i=0,a=3;i<N;a++){
       fmpz_set_si(x+i,a);
       for(int z=0;z<2;z++)for(int j=0;j<=degree[z];j++){
          fmpz_poly_evaluate_fmpz(tmp,b[z][j],x+i);
          fmpz_poly_set_coeff_fmpz(v[z],j,tmp);
       }
       if(fmpz_poly_degree(v[0])<6||fmpz_poly_degree(v[1])<9){assert(a<400);continue;}
       fmpz_poly_resultant(y+i,v[0],v[1]);i++;
    }
    fmpz_poly_interpolate_fmpz_vec(r,x,y,N);
    m=std::max(m,(int)fmpz_poly_degree(r));
    fmpz_poly_gcd(g,g,r);
 }
 printf("97 slices degree %d fixed %ld residual %ld\n",m,fmpz_poly_degree(g),m-fmpz_poly_degree(g));
 assert(m==219&&fmpz_poly_degree(g)==147);
}
