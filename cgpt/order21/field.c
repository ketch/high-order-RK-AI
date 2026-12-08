/* Small binding to FLINT arithmetic in Q(theta), theta=alpha+sqrt(3). */
#include <flint/nf_elem.h>
#include <stdlib.h>
#include <assert.h>
static nf_t K;
void start(void) {
    fmpq_poly_t p; fmpq_poly_init(p);
    int err = fmpq_poly_set_str(p,"9  21904 0 -42784 0 25816 0 -5880 0 441");
    assert(!err); nf_init(K,p); fmpq_poly_clear(p);
}
static nf_elem_struct *fresh(void) {
    nf_elem_struct *x=malloc(sizeof(*x)); nf_elem_init(x,K); return x;
}
void discard(nf_elem_struct *x) {nf_elem_clear(x,K); free(x);}
nf_elem_struct *parse(const char *s) {
    fmpq_poly_t p; fmpq_poly_init(p); int err=fmpq_poly_set_str(p,s); assert(!err);
    nf_elem_struct *x=fresh(); nf_elem_set_fmpq_poly(x,p,K); fmpq_poly_clear(p); return x;
}
int nonzero(const nf_elem_t x) {return !nf_elem_is_zero(x,K);}
#define BINARY(name,op) nf_elem_struct *name(const nf_elem_t a,const nf_elem_t b) {nf_elem_struct *x=fresh(); op(x,a,b,K);return x;}
BINARY(plus,nf_elem_add)
BINARY(minus,nf_elem_sub)
BINARY(times,nf_elem_mul)
BINARY(quot,nf_elem_div)
char *coeffs(const nf_elem_t x) {
    fmpq_poly_t p; fmpq_poly_init(p); nf_elem_get_fmpq_poly(p,x,K);
    char *s=fmpq_poly_get_str(p); fmpq_poly_clear(p); return s;
}
void drop_string(char *s) { flint_free(s); }
