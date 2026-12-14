#include "../../interior/last_pair/residue.c"
/* Return all coefficients in the node, each reduced modulo the current shape polynomial. */
elt **node_coefficients(poly *v,slong *n){
    fmpz_poly_struct *by=by_b(v,n);
    elt **out=flint_malloc((*n+1)*sizeof(elt*));
    for(slong j=0;j<*n;j++){
        out[j]=fresh();nmod_poly_t a;nmod_poly_init(a,prime);
        fmpz_poly_get_nmod_poly(a,by+j);nmod_poly_rem(out[j],a,modulus);
        ulong s=nmod_div(fmpz_fdiv_ui(fmpq_numref(v->content),prime),fmpz_fdiv_ui(fmpq_denref(v->content),prime),a->mod);
        nmod_poly_scalar_mul_nmod(out[j],out[j],s);
        nmod_poly_clear(a);fmpz_poly_clear(by+j);
    }flint_free(by);return out;
}
void release_vector(void *v){flint_free(v);}
