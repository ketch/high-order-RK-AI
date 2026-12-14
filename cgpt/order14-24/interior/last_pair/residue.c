/* Exact finite-algebra arithmetic. An attempted inverse exposes any necessary split. */
#include "../poly.c"
typedef nmod_poly_struct elt;
static ulong prime;
static nmod_poly_t modulus, rev;
void init_res(ulong p){prime=p;nmod_poly_init(modulus,p);nmod_poly_init(rev,p);}
static elt *fresh(void){elt *v=flint_malloc(sizeof(elt));nmod_poly_init(v,prime);return v;}
void release_res(elt *v){nmod_poly_clear(v);flint_free(v);}
elt *load_words(const char *s){
    elt *v=fresh();
    for(int i=0;*s;i++){
        char *end;ulong n=strtoul(s,&end,10);
        if(s==end)break;
        nmod_poly_set_coeff_ui(v,i,n%prime);s=end;
    }return v;
}
int resdegree(elt *v){return nmod_poly_degree(v);}
ulong coefficient(elt *v,slong k){return nmod_poly_get_coeff_ui(v,k);}
void set_modulus(elt *v){
    nmod_poly_make_monic(modulus,v);
    nmod_poly_reverse(rev,modulus,modulus->length);
    nmod_poly_inv_series(rev,rev,modulus->length);
}
elt *operation(char tag,elt *a,elt *b){
    elt *v=fresh();
    switch(tag){
        case '+':nmod_poly_add(v,a,b);break;
        case '-':nmod_poly_sub(v,a,b);break;
        case '*':nmod_poly_mulmod_preinv(v,a,b,modulus,rev);break;
        case 'g':nmod_poly_gcd(v,a,b);break;
        case '%':nmod_poly_rem(v,a,b);break;
        case '/':if(!nmod_poly_divides(v,a,b))abort();break;
        case 'i':if(!nmod_poly_invmod(v,a,modulus)){release_res(v);return NULL;}break;
        case 'm':nmod_poly_rem(v,a,modulus);break;
        default:abort();
    }return v;
}
elt *sq_layer(elt *v,int e){
    nmod_poly_factor_t fac;nmod_poly_factor_init(fac);
    nmod_poly_factor_squarefree(fac,v);elt *s=fresh();nmod_poly_one(s);
    for(int j=0;j<fac->num;j++)if(fac->exp[j]==e)nmod_poly_set(s,fac->p+j);
    nmod_poly_factor_clear(fac);return s;
}
/* Horner in x, with polynomial-in-k coefficients reduced modulo the current factor. */
elt *evaluate_shape(poly *v,elt *x){
    slong n;fmpz_poly_struct *by=by_b(v,&n);
    elt *out=fresh();nmod_poly_t t;nmod_poly_init(t,prime);
    ulong den=fmpz_fdiv_ui(fmpq_denref(v->content),prime);if(!den)abort();
    ulong content=nmod_div(fmpz_fdiv_ui(fmpq_numref(v->content),prime),den,out->mod);
    for(slong j=n-1;j>=0;j--){
        nmod_poly_mulmod_preinv(out,out,x,modulus,rev);
        fmpz_poly_get_nmod_poly(t,by+j);nmod_poly_rem(t,t,modulus);
        nmod_poly_add(out,out,t);fmpz_poly_clear(by+j);
    }flint_free(by);nmod_poly_clear(t);
    nmod_poly_scalar_mul_nmod(out,out,content);return out;
}
/* Leading coefficient as a polynomial in x, in the current k residue algebra. */
elt *leading_x(poly *v){
    slong n;fmpz_poly_struct *by=by_b(v,&n);
    elt *out=fresh();
    if(n){
        fmpz_poly_get_nmod_poly(out,by+n-1);nmod_poly_rem(out,out,modulus);
    }
    for(slong j=0;j<n;j++)fmpz_poly_clear(by+j);
    flint_free(by);
    ulong den=fmpz_fdiv_ui(fmpq_denref(v->content),prime);if(!den)abort();
    ulong scalar=nmod_div(fmpz_fdiv_ui(fmpq_numref(v->content),prime),den,out->mod);
    nmod_poly_scalar_mul_nmod(out,out,scalar);return out;
}
