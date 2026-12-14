/* Primitive rational factors of the univariate denominator. Coefficients ascend. */
#include <flint/fmpz.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_poly.h>
#include <cassert>
int main(){
 fmpz_poly_t h;fmpz_poly_init(h);fmpz_t x;fmpz_init(x);
 for(int i=0;i<440;i++){assert(fmpz_fread(stdin,x)>0);fmpz_poly_set_coeff_fmpz(h,i,x);}
 fmpz_poly_factor_t a;fmpz_poly_factor_init(a);fmpz_poly_factor(a,h);
 for(int i=0;i<a->num;i++){printf("%ld ",a->exp[i]);fmpz_poly_print(a->p+i);puts("");}
 fmpz_poly_factor_clear(a);fmpz_poly_clear(h);fmpz_clear(x);
}
