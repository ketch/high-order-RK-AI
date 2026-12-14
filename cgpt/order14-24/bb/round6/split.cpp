#include <initializer_list>
// Verify known factors by exact division, then split the remaining primitive polynomial.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <cassert>
#include <cstdio>
int main(int argc,char**argv){
 fmpz_poly_t h,A,t,V,base;for(auto p:{h,A,t,V,base})fmpz_poly_init(p);
 FILE* src=fopen(argv[1],"r");assert(src&&fmpz_poly_fread(src,h));fclose(src);
 fmpz_poly_primitive_part(h,h);fmpz_poly_set(base,h);fmpz_poly_one(V);
 int k;
 while(scanf("%d",&k)==1){
  assert(k>0&&fmpz_poly_fread(stdin,A));
  fmpz_poly_pow(t,A,k);assert(fmpz_poly_divides(h,h,t));fmpz_poly_mul(V,V,t);
  printf("%d ",k);fmpz_poly_print(A);puts("");fflush(stdout);
 }
 fprintf(stderr,"residual degree %ld max bits %ld\n",fmpz_poly_degree(h),fmpz_poly_max_bits(h));
 fmpz_poly_factor_t a;fmpz_poly_factor_init(a);fmpz_poly_factor(a,h);
 for(int i=0;i<a->num;i++){
  fprintf(stderr,"factor %ld power %ld\n",fmpz_poly_degree(a->p+i),a->exp[i]);fflush(stderr);
  printf("%ld ",a->exp[i]);fmpz_poly_print(a->p+i);puts("");
  fmpz_poly_pow(t,a->p+i,a->exp[i]);fmpz_poly_mul(V,V,t);
 }
 if(!fmpz_poly_equal(V,base)){fmpz_poly_neg(V,V);assert(fmpz_poly_equal(V,base));}
}
