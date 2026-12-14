// Exact projections of X=0 and n_6=0 on the primitive moving plane curve.
#include "arith.hpp"
#include <flint/fmpz_vec.h>
#include <flint/fmpz_poly_factor.h>
int main(int argc,char**argv){
 assert(argc==2);
 FILE*fp=fopen(argv[1],"r");assert(fp);
 fmpz_poly_t c[325],A,B,h;
 for(auto&r:c){
   fmpz_poly_init(r);fmpz_t v;fmpz_init(v);
   for(int i=0;i<=420;i++){assert(fmpz_fread(fp,v)>0);fmpz_poly_set_coeff_fmpz(r,i,v);}
   fmpz_clear(v);
 }
 fclose(fp);
 fmpz_poly_init(A);fmpz_poly_init(B);fmpz_poly_init(h);
 // 2*420 + 2*324. Evaluate once per integer site plus controls.
 const int n=1489;fmpz *x=_fmpz_vec_init(n+2),*v=_fmpz_vec_init(n+2);
 fmpz_t u;fmpz_init(u);
 for(int i=0;i<n+2;i++){
   long k=i-n/2;fmpz_set_si(x+i,k);
   for(int j=0;j<=324;j++){
     fmpz_poly_evaluate_fmpz(u,c[j],x+i);fmpz_poly_set_coeff_fmpz(A,j,u);
   }
   fmpz_poly_set_coeff_si(B,2,3*k-8);
   fmpz_poly_set_coeff_si(B,1,-3*k*k+5*k+10);
   fmpz_poly_set_coeff_si(B,0,10*k*k-20*k);
   assert(B->length==3);
   fmpz_poly_resultant(v+i,B,A);
   if(A->length)for(int l=A->length;l<325;l++)fmpz_mul_si(v+i,v+i,3*k-8);
 }
 fmpz_poly_interpolate_fmpz_vec(h,x,v,n);
 for(int i=n;i<n+2;i++){fmpz_poly_evaluate_fmpz(u,h,x+i);assert(fmpz_equal(u,v+i));}
 for(auto*F:{c[0],h}){
   fmpz_poly_factor_t t;fmpz_poly_factor_init(t);
   fmpz_poly_factor_squarefree(t,F);
   for(int j=0;j<t->num;j++){
      printf("%ld %ld ",t->exp[j],t->p[j].length-1);
      if(t->p[j].length<=31)fmpz_poly_print_pretty(t->p+j,"k");puts("");
   }
   fmpz_poly_factor_clear(t);
 }
 progress("support");
}
