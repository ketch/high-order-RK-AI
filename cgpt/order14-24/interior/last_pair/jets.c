/* Affine blowups and truncated rational series for the normalized opening curve. */
#include "../poly.c"
poly *composition(poly *v, poly *x, poly *y) {
    fmpq_mpoly_struct *args[2]={x,y};
    poly *out=newpoly();
    if(!fmpq_mpoly_compose_fmpq_mpoly(out,v,args,ctx,ctx))abort();
    return out;
}
slong u_order(poly *v) {
    slong ord=WORD_MAX;
    for(slong i=0;i<v->zpoly->length;i++)
        ord=FLINT_MIN(ord,(slong)fmpq_mpoly_get_term_var_exp_ui(v,i,0,ctx));
    return ord;
}
poly *reverse_variable(poly *v,slong variable,slong degree) {
    poly *out=newpoly();
    ulong exp[2]; fmpq_t co;fmpq_init(co);
    for(slong i=0;i<v->zpoly->length;i++){
        fmpq_mpoly_get_term_exp_ui(exp,v,i,ctx);
        fmpq_mpoly_get_term_coeff_fmpq(co,v,i,ctx);
        if((slong)exp[variable]>degree)abort();
        exp[variable]=degree-exp[variable];
        fmpq_mpoly_set_coeff_fmpq_ui(out,co,exp,ctx);
    }
    fmpq_clear(co);
    return out;
}
static void series(fmpq_poly_t out,poly *v,const fmpq_poly_t Y,slong prec) {
    slong d=fmpq_mpoly_degree_si(v,1,ctx);
    if(d<0){fmpq_poly_zero(out);return;}
    fmpq_poly_struct *rows=flint_malloc((d+1)*sizeof(*rows));
    for(slong j=0;j<=d;j++)fmpq_poly_init(rows+j);
    ulong e[2];fmpq_t c;fmpq_init(c);
    for(slong i=0;i<v->zpoly->length;i++){
        fmpq_mpoly_get_term_exp_ui(e,v,i,ctx);
        if(e[0]>=(ulong)prec)continue;
        fmpq_mpoly_get_term_coeff_fmpq(c,v,i,ctx);
        fmpq_poly_set_coeff_fmpq(rows+e[1],e[0],c);
    }
    fmpq_poly_set(out,rows+d);
    for(slong j=d-1;j>=0;j--){
        fmpq_poly_mullow(out,out,Y,prec);fmpq_poly_add(out,out,rows+j);
    }
    for(slong j=0;j<=d;j++)fmpq_poly_clear(rows+j);
    flint_free(rows);fmpq_clear(c);
}
static poly *pack_series(const fmpq_poly_t s){
    poly *out=newpoly();fmpq_t z;fmpq_init(z);
    for(slong i=0;i<s->length;i++){
        fmpq_poly_get_coeff_fmpq(z,s,i);ulong e[2]={(ulong)i,0};
        if(!fmpq_is_zero(z))fmpq_mpoly_set_coeff_fmpq_ui(out,z,e,ctx);
    }
    fmpq_clear(z);return out;
}
static void unpack_series(fmpq_poly_t out,poly *v) {
    fmpq_t z;fmpq_init(z);ulong e[2];
    for(slong i=0;i<v->zpoly->length;i++){
        fmpq_mpoly_get_term_exp_ui(e,v,i,ctx);if(e[1])abort();
        fmpq_mpoly_get_term_coeff_fmpq(z,v,i,ctx);fmpq_poly_set_coeff_fmpq(out,e[0],z);
    }
    fmpq_clear(z);
}
poly *branch_jet(poly *C,poly *constant,slong prec) {
    fmpq_poly_t Y,F,T;fmpq_poly_init(Y);fmpq_poly_init(F);fmpq_poly_init(T);
    poly *der=newpoly();fmpq_mpoly_derivative(der,C,1,ctx);unpack_series(Y,constant);
    for(slong level=1;level<prec;level*=2){
        slong n=FLINT_MIN(prec,level*2);series(F,C,Y,n);series(T,der,Y,n);
        fmpq_poly_div_series(F,F,T,n);fmpq_poly_sub(Y,Y,F);
    }
    series(F,C,Y,prec);if(!fmpq_poly_is_zero(F))abort();
    poly *out=pack_series(Y);
    fmpq_poly_clear(Y);fmpq_poly_clear(F);fmpq_poly_clear(T);clearpoly(der);return out;
}
poly *series_value(poly *v,poly *y,slong prec){
    fmpq_poly_t Y,F;fmpq_poly_init(Y);fmpq_poly_init(F);
    unpack_series(Y,y);series(F,v,Y,prec);poly *out=pack_series(F);
    fmpq_poly_clear(Y);fmpq_poly_clear(F);return out;
}
/* Hensel lifting over the local ring of a monic irreducible base polynomial. */
static void evalmod(fmpq_poly_t out,poly *v,const fmpq_poly_t Y,const fmpq_poly_t mod){
    slong d=fmpq_mpoly_degree_si(v,1,ctx);
    if(d<0){fmpq_poly_zero(out);return;}
    fmpq_poly_struct *r=flint_malloc((d+1)*sizeof(*r));
    for(slong j=0;j<=d;j++)fmpq_poly_init(r+j);
    fmpq_t co;fmpq_init(co);ulong e[2];
    for(slong i=0;i<v->zpoly->length;i++){
        fmpq_mpoly_get_term_exp_ui(e,v,i,ctx);fmpq_mpoly_get_term_coeff_fmpq(co,v,i,ctx);
        fmpq_poly_set_coeff_fmpq(r+e[1],e[0],co);
    }
    fmpq_poly_zero(out);
    for(slong j=d;j>=0;j--){
        fmpq_poly_mul(out,out,Y);fmpq_poly_add(out,out,r+j);fmpq_poly_rem(out,out,mod);
        fmpq_poly_clear(r+j);
    }
    flint_free(r);fmpq_clear(co);
}
poly *modular_value(poly *v,poly *y,poly *mod){
    fmpq_poly_t Y,M,F;fmpq_poly_init(Y);fmpq_poly_init(M);fmpq_poly_init(F);
    unpack_series(Y,y);unpack_series(M,mod);evalmod(F,v,Y,M);poly *out=pack_series(F);
    fmpq_poly_clear(Y);fmpq_poly_clear(M);fmpq_poly_clear(F);return out;
}
poly *modular_branch(poly *C,poly *root,poly *raw,slong prec){
    fmpq_poly_t Y,L,M,F,T,B,G,A;fmpq_poly_init(Y);fmpq_poly_init(L);fmpq_poly_init(M);
    fmpq_poly_init(F);fmpq_poly_init(T);fmpq_poly_init(B);fmpq_poly_init(G);fmpq_poly_init(A);
    unpack_series(Y,root);unpack_series(L,raw);
    poly *der=newpoly();fmpq_mpoly_derivative(der,C,1,ctx);
    for(slong j=1;j<prec;j*=2){
        fmpq_poly_pow(M,L,FLINT_MIN(2*j,prec));evalmod(F,C,Y,M);evalmod(T,der,Y,M);
        fmpq_poly_xgcd(G,A,B,T,M);if(!fmpq_poly_is_one(G))abort();
        fmpq_poly_mul(F,F,A);fmpq_poly_sub(Y,Y,F);fmpq_poly_rem(Y,Y,M);
    }
    evalmod(F,C,Y,M);if(!fmpq_poly_is_zero(F))abort();
    poly *out=pack_series(Y);clearpoly(der);
    fmpq_poly_clear(Y);fmpq_poly_clear(L);fmpq_poly_clear(M);fmpq_poly_clear(F);
    fmpq_poly_clear(T);fmpq_poly_clear(B);fmpq_poly_clear(G);fmpq_poly_clear(A);return out;
}
/* Homogeneous sextic discriminant in the surviving shape coordinate at one place. */
void scale_disc_slice(poly **co,slong k,slong p,slong *out){
    slong d=0;
    nmod_poly_struct coeff[7];
    for(slong i=0;i<7;i++){
        slong n=1+fmpq_mpoly_degree_si(co[i],1,ctx);
        slong *r=flint_calloc(n,sizeof(slong));if(!slice(co[i],k,p,r,n))abort();
        nmod_poly_init(coeff+i,p);for(slong j=0;j<n;j++)nmod_poly_set_coeff_ui(coeff+i,j,r[j]);
        d=FLINT_MAX(d,n-1);flint_free(r);
    }
    slong n=10*d+1;if(n>481||n>p)abort();
    ulong X[481],V[481];nmod_poly_t f,g;nmod_poly_init(f,p);nmod_poly_init(g,p);
    for(slong j=0;j<n;j++){
        X[j]=j;
        for(slong i=0;i<7;i++)nmod_poly_set_coeff_ui(f,i,nmod_poly_evaluate_nmod(coeff+i,j));
        slong deg=nmod_poly_degree(f);
        V[j]=deg<5?0:nmod_poly_discriminant(f);
        if(deg==5){
            ulong lead=nmod_poly_get_coeff_ui(f,5);V[j]=nmod_mul(V[j],nmod_mul(lead,lead,f->mod),f->mod);
        }
    }
    nmod_poly_interpolate_nmod_vec(g,X,V,n);
    for(slong j=0;j<481;j++)out[j]=nmod_poly_get_coeff_ui(g,j);
    for(slong i=0;i<7;i++)nmod_poly_clear(coeff+i);
    nmod_poly_clear(f);nmod_poly_clear(g);
}
/* Weighted evaluation in Q[k]/L^precision of the reduced universal discriminant. */
typedef struct { slong e[5]; fmpz_t c;} disc_term;
static disc_term *disc_terms; static slong term_count;
void set_terms(const char *text){
    if(disc_terms)return;
    const char *p=text;sscanf(p,"%ld",&term_count);p=strchr(p,'\n')+1;
    disc_terms=flint_malloc(sizeof(disc_term)*term_count);
    for(slong i=0;i<term_count;i++){
        disc_term *t=disc_terms+i;
        for(slong j=0;j<5;j++){char *end;t->e[j]=strtol(p,&end,10);p=end;}
        while(*p==' ')p++;
        const char *end=strchr(p,'\n');char *v=flint_malloc(end-p+1);
        memcpy(v,p,end-p);v[end-p]=0;fmpz_init(t->c);if(fmpz_set_str(t->c,v,10))abort();
        flint_free(v);p=end+1;
    }
}
slong weighted_order(poly **units,const slong *weights,poly *L,slong prec){
    if(!disc_terms)abort();slong low=WORD_MAX,cap=0;
    slong *w=flint_malloc(term_count*sizeof(slong));
    for(slong i=0;i<term_count;i++){
        w[i]=0;for(slong j=0;j<5;j++){w[i]+=weights[j]*disc_terms[i].e[j];cap=FLINT_MAX(cap,disc_terms[i].e[j]);}
        low=FLINT_MIN(low,w[i]);
    }
    fmpq_poly_t linear,mod,prod,S,tmp;fmpq_poly_init(linear);fmpq_poly_init(mod);fmpq_poly_init(prod);fmpq_poly_init(S);fmpq_poly_init(tmp);
    unpack_series(linear,L);fmpq_poly_pow(mod,linear,prec);
    fmpq_poly_struct *powers=flint_malloc((cap+1)*5*sizeof(*powers));
    fmpq_poly_struct *pieces=flint_malloc(prec*sizeof(*pieces));
    for(slong i=0;i<prec;i++)fmpq_poly_init(pieces+i);
    for(slong i=0;i<5;i++){
        fmpq_poly_struct *row=powers+i*(cap+1);
        for(slong j=0;j<=cap;j++)fmpq_poly_init(row+j);
        fmpq_poly_one(row);unpack_series(row+1,units[i]);fmpq_poly_rem(row+1,row+1,mod);
        for(slong j=2;j<=cap;j++){fmpq_poly_mul(tmp,row+j-1,row+1);fmpq_poly_rem(row+j,tmp,mod);}
    }
    for(slong i=0;i<term_count;i++){
        slong weight=w[i]-low;if(weight>=prec)continue;
        fmpq_poly_one(prod);
        for(slong j=0;j<5;j++)if(disc_terms[i].e[j]){
            fmpq_poly_mul(tmp,prod,powers+j*(cap+1)+disc_terms[i].e[j]);fmpq_poly_rem(prod,tmp,mod);
        }
        fmpq_poly_scalar_mul_fmpz(prod,prod,disc_terms[i].c);fmpq_poly_add(pieces+weight,pieces+weight,prod);
    }
    for(slong j=prec-1;j>=0;j--){
        fmpq_poly_mul(tmp,S,linear);fmpq_poly_add(tmp,tmp,pieces+j);fmpq_poly_rem(S,tmp,mod);
        fmpq_poly_clear(pieces+j);
    }
    slong gain=0;
    if(!fmpq_poly_is_zero(S))while(fmpq_poly_divides(tmp,S,linear)){gain++;fmpq_poly_swap(S,tmp);}
    else gain=prec;
    for(slong i=0;i<5*(cap+1);i++)fmpq_poly_clear(powers+i);
    flint_free(pieces);flint_free(powers);flint_free(w);
    fmpq_poly_clear(linear);fmpq_poly_clear(mod);fmpq_poly_clear(prod);fmpq_poly_clear(S);fmpq_poly_clear(tmp);
    return low+gain;
}
poly *partial_derivative(poly *v,slong j){
    poly *d=newpoly();fmpq_mpoly_derivative(d,v,j,ctx);return d;
}
