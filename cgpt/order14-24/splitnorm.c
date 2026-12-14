#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz_mpoly.h>
/* Take the norm in the ordered-root algebra. Each defining polynomial
   has a monic leading monomial in a different variable in lex order. */
int main(void) {
    const char *vars[]={"W","V","U","b"};
    fmpz_mpoly_ctx_t ctx;
    flint_set_num_threads(1);
    fmpz_mpoly_ctx_init(ctx,4,ORD_LEX);
    fmpz_mpoly_struct A[4];
    fmpz_mpoly_t q,r;
    fmpz_mpoly_init(q,ctx); fmpz_mpoly_init(r,ctx);
    char *str=NULL;size_t n=0;
    for(int i=0;i<4;i++){
        fmpz_mpoly_init(A+i,ctx);
        ssize_t len=getline(&str,&n,stdin); if(len<0)return 1;
        if(len && str[len-1]=='\n')str[len-1]=0;
        if(fmpz_mpoly_set_str_pretty(A+i,str,vars,ctx))return 1;
    }
    free(str);
    for(int i=0;i<3;i++){
        for(int j=i;j<3;j++){
            fmpz_mpoly_divrem(q,r,A+3,A+j,ctx);
            fmpz_mpoly_swap(r,A+3,ctx);
        }
        if(!fmpz_mpoly_resultant(r,A+i,A+3,i,ctx))return 2;
        fmpz_mpoly_swap(r,A+3,ctx);
    }
    str=fmpz_mpoly_get_str_pretty(A+3,vars,ctx);puts(str);flint_free(str);
    for(int i=0;i<4;i++)fmpz_mpoly_clear(A+i,ctx);
    fmpz_mpoly_clear(q,ctx);fmpz_mpoly_clear(r,ctx);fmpz_mpoly_ctx_clear(ctx);
    return 0;
}
