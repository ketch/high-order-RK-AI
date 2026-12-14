/* Integer multivariate resultants. Input P and two polynomials in (b,k,z).
   Take the resultant in z, then its norm across the monic k-equation P. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>

static int readpoly(fmpz_mpoly_t f, const fmpz_mpoly_ctx_t ctx) {
    const char *const vars[]={"b","k","z"};
    char *line=NULL;
    size_t cap=0;
    ssize_t n=getline(&line,&cap,stdin);
    if (n<0) { free(line); return 0; }
    if (n && line[n-1]=='\n') line[n-1]=0;
    int ok=fmpz_mpoly_set_str_pretty(f,line,(const char **)vars,ctx)==0;
    free(line);
    return ok;
}
int main(void) {
    flint_set_num_threads(1);
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx,3,ORD_LEX);
    fmpz_mpoly_t P,F,G,R;
    fmpz_mpoly_init(P,ctx); fmpz_mpoly_init(F,ctx);
    fmpz_mpoly_init(G,ctx); fmpz_mpoly_init(R,ctx);
    if (!readpoly(P,ctx)||!readpoly(F,ctx)||!readpoly(G,ctx)) return 1;
    if (!fmpz_mpoly_resultant(R,F,G,2,ctx)) return 2;
    /* At integer b, interpolate the norm in b. Degrees bounded by Bezout
       for the two polynomials P,R in (b,k). Specialization below keeps
       both formal k-degrees, including simultaneous leading drops. */
    const slong D=fmpz_mpoly_total_degree_si(P,ctx)*fmpz_mpoly_total_degree_si(R,ctx);
    if(D<0 || D>2200)return 3;
    fmpz_poly_t pk,rk,norm;
    fmpz_poly_init(pk);fmpz_poly_init(rk);fmpz_poly_init(norm);
    fmpz *bx=_fmpz_vec_init(D+1), *vals=_fmpz_vec_init(D+1);
    fmpz_t lead;
    fmpz_init(lead);
    slong deg_r=fmpz_mpoly_degree_si(R,1,ctx), deg_p=fmpz_mpoly_degree_si(P,1,ctx);
    for(slong j=0;j<=D;j++){
        fmpz_set_si(bx+j,j-D/2);
        if(!fmpz_mpoly_evaluate_one_fmpz(F,P,0,bx+j,ctx)||
           !fmpz_mpoly_evaluate_one_fmpz(G,R,0,bx+j,ctx)||
           !fmpz_mpoly_get_fmpz_poly(pk,F,1,ctx)||!fmpz_mpoly_get_fmpz_poly(rk,G,1,ctx))return 4;
        fmpz_poly_resultant(vals+j,pk,rk);
        slong dp=fmpz_poly_degree(pk), dr=fmpz_poly_degree(rk);
        if(dp<deg_p && dr<deg_r)fmpz_zero(vals+j);
        else if(!fmpz_is_zero(vals+j) && dp<deg_p){
            fmpz_pow_ui(lead,fmpz_poly_lead(rk),deg_p-dp);
            fmpz_mul(vals+j,vals+j,lead);
            if(((deg_p-dp)*dr)%2)fmpz_neg(vals+j,vals+j);
        }else if(!fmpz_is_zero(vals+j) && fmpz_poly_degree(rk)<deg_r){
            fmpz_pow_ui(lead,fmpz_poly_lead(pk),deg_r-fmpz_poly_degree(rk));
            fmpz_mul(vals+j,vals+j,lead);
        }
    }
    fmpz_poly_interpolate_fmpz_vec(norm,bx,vals,D+1);
    fmpz_poly_primitive_part(norm,norm);
    /* Strip known boundary values over Z, keeping multiplicities. */
    printf("%ld",(long)fmpz_poly_degree(norm));
    for (slong v=-5;v<=13;v++) {
        slong count=0;
        fmpz_poly_zero(pk);fmpz_poly_set_coeff_si(pk,0,-v);fmpz_poly_set_coeff_si(pk,1,1);
        while(!fmpz_poly_is_zero(norm) && fmpz_poly_divides(rk,norm,pk)){
            fmpz_poly_swap(rk,norm);count++;
        }
        printf(" %ld",(long)count);
    }
    while (readpoly(F,ctx)) {
        if(!fmpz_mpoly_get_fmpz_poly(pk,F,0,ctx)||fmpz_poly_degree(pk)<1)return 5;
        slong count=0;
        while(!fmpz_poly_is_zero(norm) && fmpz_poly_divides(rk,norm,pk)){
            fmpz_poly_swap(rk,norm);count++;
        }
        printf(" %ld",(long)count);
    }
    printf("\n%ld",(long)fmpz_poly_degree(norm));
    for(slong j=0;j<=fmpz_poly_degree(norm);j++){
        printf(" %lu",(unsigned long)fmpz_fdiv_ui(fmpz_poly_get_coeff_ptr(norm,j),1009));
    }
    puts("");
    if(getenv("RK_PRINT_SMALL") && fmpz_poly_degree(norm)<=150){fmpz_poly_print(norm);puts("");}
    _fmpz_vec_clear(bx,D+1);_fmpz_vec_clear(vals,D+1);
    fmpz_poly_clear(pk);fmpz_poly_clear(rk);fmpz_poly_clear(norm);fmpz_clear(lead);
    fmpz_mpoly_clear(P,ctx);fmpz_mpoly_clear(F,ctx);
    fmpz_mpoly_clear(G,ctx);fmpz_mpoly_clear(R,ctx);fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
