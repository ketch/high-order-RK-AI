#define _POSIX_C_SOURCE 200809L
#include <stdlib.h>
#include <stdio.h>
#include <flint/nmod_mpoly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod.h>
#include <flint/nmod_poly_factor.h>
#define PRIME 65521UL
/* A specialization of the final projection. All entries are in F_65521. */
static ulong *eval(const nmod_mpoly_t a,slong d,slong n,ulong *xs,const nmod_mpoly_ctx_t ctx){
    nmod_poly_struct *q=flint_malloc((d+1)*sizeof(*q));
    for(slong i=0;i<=d;i++)nmod_poly_init(q+i,PRIME);
    for(slong i=0;i<nmod_mpoly_length(a,ctx);i++){
        ulong e[4];nmod_mpoly_get_term_exp_ui(e,a,i,ctx);
        if(e[0]||e[1])abort();
        nmod_poly_set_coeff_ui(q+e[2],e[3],nmod_mpoly_get_term_coeff_ui(a,i,ctx));
    }
    ulong *v=flint_malloc((d+1)*n*sizeof(*v));
    for(slong i=0;i<=d;i++){
        nmod_poly_evaluate_nmod_vec_fast(v+i*n,q+i,xs,n);nmod_poly_clear(q+i);
    }
    flint_free(q);return v;
}
int main(void){
    flint_set_num_threads(1);
    const char *vars[]={"X","Y","k","b"};
    nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx,4,ORD_LEX,PRIME);
    nmod_mpoly_struct A[5];
    for(int i=0;i<5;i++)nmod_mpoly_init(A+i,ctx);
    char *s=NULL;size_t cap=0;
    for(int i=0;i<4;i++){
        ssize_t n=getline(&s,&cap,stdin);if(n<=0)return 1;
        if(s[n-1]=='\n')s[n-1]=0;
        if(nmod_mpoly_set_str_pretty(A+i,s,vars,ctx))return 1;
    }
    free(s);
    if(nmod_mpoly_degree_si(A+2,0,ctx)!=2 || nmod_mpoly_degree_si(A+3,0,ctx)!=4 ||
       nmod_mpoly_degree_si(A+1,1,ctx)!=3)return 2;
    if(!nmod_mpoly_resultant(A+4,A+2,A+3,0,ctx))return 2;
    slong dy=nmod_mpoly_degree_si(A+4,1,ctx);
    if(!nmod_mpoly_resultant(A+3,A+1,A+4,1,ctx))return 2;
    slong dp=nmod_mpoly_degree_si(A,2,ctx),dr=nmod_mpoly_degree_si(A+3,2,ctx);
    printf("[M] intermediate projection degrees in Y,c and curve degree in c: %ld %ld %ld\n",
           (long)dy,(long)dr,(long)dp);
    if(dy!=18 || dr!=228 || dp!=21)return 2;
    slong n=1+dp*nmod_mpoly_degree_si(A+3,3,ctx)+dr*nmod_mpoly_degree_si(A,3,ctx);
    if(n>=PRIME||n>12000)return 3;
    ulong *xs=flint_malloc(n*sizeof(ulong)),*v=flint_malloc(n*sizeof(ulong));
    for(slong j=0;j<n;j++)xs[j]=j;
    ulong *ep=eval(A,dp,n,xs,ctx),*er=eval(A+3,dr,n,xs,ctx);
    nmod_poly_t P,R,N;nmod_poly_init(P,PRIME);nmod_poly_init(R,PRIME);nmod_poly_init(N,PRIME);
    for(slong j=0;j<n;j++){
        for(slong i=0;i<=dp;i++)nmod_poly_set_coeff_ui(P,i,ep[i*n+j]);
        for(slong i=0;i<=dr;i++)nmod_poly_set_coeff_ui(R,i,er[i*n+j]);
        slong u=dp-nmod_poly_degree(P),w=dr-nmod_poly_degree(R);
        v[j]=nmod_poly_resultant(P,R);
        if(u && w)v[j]=0;
        else if(v[j] && u){
            v[j]=nmod_mul(v[j],nmod_pow_ui(*nmod_poly_lead(R),u,R->mod),R->mod);
            if((u*dr)%2)v[j]=nmod_neg(v[j],R->mod);
        }else if(v[j] && w)v[j]=nmod_mul(v[j],nmod_pow_ui(*nmod_poly_lead(P),w,P->mod),P->mod);
    }
    nmod_poly_interpolate_nmod_vec_fast(N,xs,v,n);
    printf("[M] degree of the projected shape equation modulo %lu: %ld\n",PRIME,(long)nmod_poly_degree(N));
    if(nmod_poly_degree(N)!=5418)return 4;
    nmod_poly_factor_t fac;nmod_poly_factor_init(fac);nmod_poly_factor_squarefree(fac,N);
    for(slong i=0;i<fac->num;i++){
        printf("   multiplicity %ld, squarefree layer degree %ld",(long)fac->exp[i],(long)nmod_poly_degree(fac->p+i));
        for(int j=-5;j<=12;j++)if(!nmod_poly_evaluate_nmod(fac->p+i,(PRIME+j)%PRIME))printf(" b=%d",j);
        puts("");
    }
    nmod_poly_factor_clear(fac);flint_free(xs);flint_free(v);flint_free(ep);flint_free(er);
    nmod_poly_clear(P);nmod_poly_clear(R);nmod_poly_clear(N);
    for(int i=0;i<5;i++)nmod_mpoly_clear(A+i,ctx);
    nmod_mpoly_ctx_clear(ctx);return 0;
}
