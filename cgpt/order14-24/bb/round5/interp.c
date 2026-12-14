#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <stdlib.h>
/* Balanced rational interpolation by the polynomial extended Euclidean algorithm.
   The caller independently checks the proposed fraction on all remaining samples. */
void interpolate(const ulong *xs,const ulong *ys,slong n,ulong p,ulong *top,ulong *bottom){
    nmod_poly_t a,b,u,v,q,r,s;
    nmod_poly_struct *items[]={a,b,u,v,q,r,s};
    for(int i=0;i<7;i++)nmod_poly_init(items[i],p);
    nmod_poly_product_roots_nmod_vec(a,xs,n);
    nmod_poly_interpolate_nmod_vec_fast(b,xs,ys,n);nmod_poly_one(v);
    while(2*nmod_poly_degree(b)>=n){
        nmod_poly_divrem(q,r,a,b);nmod_poly_swap(a,b);nmod_poly_swap(b,r);
        nmod_poly_mul(s,q,v);nmod_poly_sub(s,u,s);nmod_poly_swap(u,v);nmod_poly_swap(v,s);
    }
    ulong k=nmod_inv(*nmod_poly_lead(v),v->mod);
    nmod_poly_scalar_mul_nmod(b,b,k);nmod_poly_scalar_mul_nmod(v,v,k);
    for(int i=0;i<n;i++){top[i]=nmod_poly_get_coeff_ui(b,i);bottom[i]=nmod_poly_get_coeff_ui(v,i);}
    for(int i=0;i<7;i++)nmod_poly_clear(items[i]);
}
static void fill(nmod_poly_t a,ulong* f,slong n){for(slong i=0;i<n;i++)nmod_poly_set_coeff_ui(a,i,f[i]);}
int check(ulong*xs,ulong*ys,slong n,ulong*top,slong dn,ulong*bot,slong dd,ulong p){
    nmod_poly_t f,g;nmod_poly_init(f,p);nmod_poly_init(g,p);fill(f,top,dn);fill(g,bot,dd);
    ulong *v=malloc(n*sizeof(ulong)),*w=malloc(n*sizeof(ulong));
    nmod_poly_evaluate_nmod_vec_fast(v,f,xs,n);nmod_poly_evaluate_nmod_vec_fast(w,g,xs,n);
    int ok=1;for(slong i=0;i<n;i++)if(!w[i]||v[i]!=nmod_mul(ys[i],w[i],f->mod)){ok=0;break;}
    nmod_poly_clear(f);nmod_poly_clear(g);free(v);free(w);return ok;
}
void factor(ulong*fs,slong n,ulong p,ulong*out){
    nmod_poly_t f;nmod_poly_init(f,p);fill(f,fs,n);nmod_poly_factor_t z;nmod_poly_factor_init(z);
    nmod_poly_factor(z,f);*out++=z->num;
    for(slong i=0;i<z->num;i++){
        *out++=z->exp[i];slong len=z->p[i].length;*out++=len;
        for(slong j=0;j<len;j++)*out++=z->p[i].coeffs[j];
    }nmod_poly_factor_clear(z);nmod_poly_clear(f);
}
/* Polynomial coefficients of a numerator given a common denominator. */
void numerator(ulong *x,ulong *y,slong n,ulong *bot,slong dd,ulong p,ulong *out){
    nmod_poly_t g,f;nmod_poly_init(g,p);nmod_poly_init(f,p);fill(g,bot,dd);
    ulong *z=malloc(n*sizeof(ulong));nmod_poly_evaluate_nmod_vec_fast(z,g,x,n);
    for(slong i=0;i<n;i++)z[i]=nmod_mul(z[i],y[i],g->mod);
    nmod_poly_interpolate_nmod_vec_fast(f,x,z,n);
    for(slong i=0;i<n;i++)out[i]=nmod_poly_get_coeff_ui(f,i);
    nmod_poly_clear(g);nmod_poly_clear(f);free(z);
}
