#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz.h>
int main(void) {
    const char *vars[]={"b","k"};
    fmpz_mpoly_ctx_t ctx;
    flint_set_num_threads(1); fmpz_mpoly_ctx_init(ctx,2,ORD_LEX);
    fmpz_mpoly_struct A[2]; fmpz_mpoly_t Q;
    fmpz_mpoly_init(Q,ctx);
    char *str=NULL;size_t cap=0;
    for(int i=0;i<2;i++){
        fmpz_mpoly_init(A+i,ctx);ssize_t n=getline(&str,&cap,stdin);
        if(n<=0)return 1;
        if(str[n-1]=='\n')str[n-1]=0;
        if(fmpz_mpoly_set_str_pretty(A+i,str,vars,ctx))return 1;
    }
    free(str);
    fmpz_poly_t h,p,norm;fmpz_poly_init(h);fmpz_poly_init(p);fmpz_poly_init(norm);
    if(!fmpz_mpoly_get_fmpz_poly(h,A,0,ctx))return 2;
    slong D=fmpz_poly_degree(h)*fmpz_mpoly_degree_si(A+1,1,ctx);
    if(D>600)return 3;
    fmpz *t=_fmpz_vec_init(D+1),*v=_fmpz_vec_init(D+1);
    fmpz_t v0;fmpz_init(v0);
    for(slong j=0;j<=D;j++){
        fmpz_set_si(t+j,j-D/2);
        if(!fmpz_mpoly_evaluate_one_fmpz(Q,A+1,1,t+j,ctx)||!fmpz_mpoly_get_fmpz_poly(p,Q,0,ctx))return 4;
        fmpz_poly_resultant(v+j,h,p);
        slong lost=fmpz_mpoly_degree_si(A+1,0,ctx)-fmpz_poly_degree(p);
        if(lost>0 && !fmpz_is_zero(v+j)){
            fmpz_pow_ui(v0,fmpz_poly_lead(h),lost);fmpz_mul(v+j,v+j,v0);
        }
    }
    fmpz_poly_interpolate_fmpz_vec(norm,t,v,D+1);fmpz_poly_primitive_part(norm,norm);
    fmpz_poly_factor_t factors;fmpz_poly_factor_init(factors);fmpz_poly_factor(factors,norm);
    for(slong j=0;j<factors->num;j++){printf("%ld ",(long)factors->exp[j]);fmpz_poly_print(factors->p+j);puts("");}
    fmpz_poly_factor_clear(factors);fmpz_clear(v0);_fmpz_vec_clear(t,D+1);_fmpz_vec_clear(v,D+1);
    fmpz_poly_clear(h);fmpz_poly_clear(p);fmpz_poly_clear(norm);
    fmpz_mpoly_clear(Q,ctx);for(int i=0;i<2;i++)fmpz_mpoly_clear(A+i,ctx);fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
