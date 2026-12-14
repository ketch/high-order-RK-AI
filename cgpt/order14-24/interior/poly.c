#include <flint/nmod.h>
#include <stdlib.h>
#include <string.h>
#include <flint/fmpq_mpoly.h>
#include <flint/fmpq_mpoly_factor.h>
/* Exact bivariate polynomials for the opening charts. */
static fmpq_mpoly_ctx_t ctx;
static const char *vars[]={"a","b"};
typedef fmpq_mpoly_struct poly;
void start(void){flint_set_num_threads(1);fmpq_mpoly_ctx_init(ctx,2,ORD_LEX);}
static poly *newpoly(void){poly *s=malloc(sizeof(*s));fmpq_mpoly_init(s,ctx);return s;}
poly *parse(const char *s){poly *p=newpoly();if(fmpq_mpoly_set_str_pretty(p,s,vars,ctx))abort();return p;}
void clearpoly(poly *s){fmpq_mpoly_clear(s,ctx);free(s);}
int iszero(poly *p){return fmpq_mpoly_is_zero(p,ctx);}
char *show(poly *p){return fmpq_mpoly_get_str_pretty(p,vars,ctx);}
void release(char *s){flint_free(s);}
poly *calc(char op,poly *u,poly *v){
    poly *p=newpoly();
    switch(op){
    case '+': fmpq_mpoly_add(p,u,v,ctx);break;
    case '-': fmpq_mpoly_sub(p,u,v,ctx);break;
    case '*': fmpq_mpoly_mul(p,u,v,ctx);break;
    case '/': if(!fmpq_mpoly_divides(p,u,v,ctx))abort();break;
    case 'g': if(!fmpq_mpoly_gcd(p,u,v,ctx))abort();break;
    case '%': 
              {poly *q=newpoly();fmpq_mpoly_divrem(q,p,u,v,ctx);clearpoly(q);}break;
    case 'r': if(!fmpq_mpoly_resultant(p,u,v,1,ctx))abort();break;
    default:abort();
    }
    return p;
}
poly **factors(poly *p,int *n){
    fmpq_mpoly_factor_t f;fmpq_mpoly_factor_init(f,ctx);
    if(!fmpq_mpoly_factor(f,p,ctx))abort();
    *n=fmpq_mpoly_factor_length(f,ctx);poly **v=malloc((1+*n)*sizeof(*v));
    for(int j=0;j<*n;j++){v[j]=newpoly();fmpq_mpoly_factor_get_base(v[j],f,j,ctx);}
    fmpq_mpoly_factor_clear(f,ctx);return v;
}
void free_list(poly **p){free(p);}
long degree(poly *p,int var){return fmpq_mpoly_degree_si(p,var,ctx);}
/* Evaluate coefficients in b after fixing a modulo p. Nonintegral content
   at the chosen prime is reported to the caller. */
int slice(poly *s,long pa,long p,long *out,long n){
    if(fmpz_fdiv_ui(fmpq_denref(s->content),p)==0)return 0;
    nmod_t mod;nmod_init(&mod,p);
    ulong scale=nmod_div(fmpz_fdiv_ui(fmpq_numref(s->content),p),fmpz_fdiv_ui(fmpq_denref(s->content),p),mod);
    fmpz_t u;fmpz_init(u);
    for(slong i=0;i<fmpq_mpoly_length(s,ctx);i++){
        ulong e[2];fmpq_mpoly_get_term_exp_ui(e,s,i,ctx);
        if(e[1]>=(ulong)n)abort();
        fmpz_mpoly_get_term_coeff_fmpz(u,s->zpoly,i,ctx->zctx);
        ulong a=nmod_mul(scale,fmpz_fdiv_ui(u,p),mod);
        out[e[1]]=nmod_add(out[e[1]],nmod_mul(a,nmod_pow_ui(pa,e[0],mod),mod),mod);
    }
    fmpz_clear(u);return 1;
}
/* Simple finite roots of a univariate rational polynomial in a, at a good prime. */
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
int simple_roots(poly *s,long p,long *out){
    if(fmpz_fdiv_ui(fmpq_denref(s->content),p)==0)return -1;
    nmod_poly_t f;nmod_poly_init(f,p);
    fmpz_t u;fmpz_init(u);
    for(slong i=0;i<fmpq_mpoly_length(s,ctx);i++){
        ulong e[2];fmpq_mpoly_get_term_exp_ui(e,s,i,ctx);if(e[1])abort();
        fmpz_mpoly_get_term_coeff_fmpz(u,s->zpoly,i,ctx->zctx);
        nmod_poly_set_coeff_ui(f,e[0],fmpz_fdiv_ui(u,p));
    }
    int count=0;
    if(nmod_poly_degree(f)==fmpq_mpoly_degree_si(s,0,ctx)){
        nmod_poly_factor_t g;nmod_poly_factor_init(g);nmod_poly_roots(g,f,1);
        for(slong i=0;i<g->num;i++)if(g->exp[i]==1){
            ulong t=nmod_poly_get_coeff_ui(g->p+i,0);
            out[count++]=t?p-t:0;
        }
        nmod_poly_factor_clear(g);
    }
    fmpz_clear(u);nmod_poly_clear(f);return count;
}

/* Projective remainder in b over Q(a). The content removed at the end is
   returned separately, so its zeros can be sent to the vertical-fibre check. */
#include <flint/fmpz_poly.h>
static fmpz_poly_struct *by_b(poly *v,slong *n){
    *n=fmpq_mpoly_degree_si(v,1,ctx)+1;
    fmpz_poly_struct *r=flint_malloc(*n*sizeof(*r));
    for(slong j=0;j<*n;j++)fmpz_poly_init(r+j);
    fmpz_t t;fmpz_init(t);
    for(slong i=0;i<fmpq_mpoly_length(v,ctx);i++){
        ulong e[2];fmpq_mpoly_get_term_exp_ui(e,v,i,ctx);
        fmpz_mpoly_get_term_coeff_fmpz(t,v->zpoly,i,ctx->zctx);
        fmpz_poly_set_coeff_fmpz(r+e[1],e[0],t);
    }
    fmpz_clear(t);return r;
}
static void putrow(poly *v,const fmpz_poly_t r,slong j){
    for(slong i=0;i<fmpz_poly_length(r);i++)if(!fmpz_is_zero(r->coeffs+i)){
        ulong e[2]={(ulong)i,(ulong)j};
        fmpz_mpoly_set_coeff_fmpz_ui(v->zpoly,r->coeffs+i,e,ctx->zctx);
    }
}
poly *brem(poly *v,poly *g, poly *content, poly *leading,slong *steps){
    slong n,d;
    fmpz_poly_struct *r=by_b(v,&n),*s=by_b(g,&d);
    if(d<2)abort();
    fmpz_poly_t t,u,w;fmpz_poly_init(t);fmpz_poly_init(u);fmpz_poly_init(w);
    *steps=0;for(slong j=n-1;j>=d-1;j--){
        if(fmpz_poly_is_zero(r+j))continue;
        (*steps)++;
        for(slong i=0;i<j;i++){
            fmpz_poly_mul(r+i,r+i,s+d-1);
            if(i>=j-d+1){fmpz_poly_mul(w,r+j,s+i-(j-d+1));fmpz_poly_sub(r+i,r+i,w);}
        }
        fmpz_poly_clear(r+j);fmpz_poly_init(r+j);
    }
    for(slong j=0;j<FLINT_MIN(n,d-1);j++)fmpz_poly_gcd(u,u,r+j);
    poly *out=newpoly();
    for(slong j=0;j<FLINT_MIN(n,d-1);j++)if(!fmpz_poly_is_zero(r+j)){
        if(!fmpz_poly_divides(t,r+j,u))abort();putrow(out,t,j);
    }
    putrow(content,u,0);putrow(leading,s+d-1,0);
    poly *arr[3]={out,content,leading};
    for(int i=0;i<3;i++){fmpq_one(arr[i]->content);fmpq_mpoly_reduce(arr[i],ctx);}
    for(slong j=0;j<n;j++)fmpz_poly_clear(r+j);
    for(slong j=0;j<d;j++)fmpz_poly_clear(s+j);
    flint_free(r);flint_free(s);fmpz_poly_clear(t);fmpz_poly_clear(u);fmpz_poly_clear(w);
    return out;
}

#include <flint/fmpz_vec.h>
#include <stdio.h>
/* For consecutive integer samples, scaled Lagrange weights share one
   factorial denominator. Assemble the interpolant by a product tree. */
static void lagrange_node(fmpz_poly_t P,fmpz_poly_t Q,const fmpz *x,
                          const fmpz *weights,slong n){
    if(n==1){
        fmpz_poly_set_coeff_fmpz(P,0,x);fmpz_poly_neg(P,P);
        fmpz_poly_set_coeff_si(P,1,1);fmpz_poly_set_fmpz(Q,weights);return;
    }
    slong k=n/2;fmpz_poly_t R,S,W;
    fmpz_poly_init(R);fmpz_poly_init(S);fmpz_poly_init(W);
    lagrange_node(P,Q,x,weights,k);lagrange_node(R,S,x+k,weights+k,n-k);
    fmpz_poly_mul(W,P,S);fmpz_poly_mul(Q,Q,R);fmpz_poly_add(Q,Q,W);
    fmpz_poly_mul(P,P,R);fmpz_poly_clear(R);fmpz_poly_clear(S);fmpz_poly_clear(W);
}
static void consecutive_interpolate(fmpz_poly_t F,const fmpz *x,fmpz *out,slong n){
    fmpz_t z;fmpz_init(z);fmpz_one(z);
    for(slong i=0;i<n;i++){
        fmpz_mul(out+i,out+i,z);if((n-1-i)%2)fmpz_neg(out+i,out+i);
        if(i+1<n){fmpz_mul_ui(z,z,n-1-i);fmpz_divexact_ui(z,z,i+1);}
    }
    fmpz_poly_t P;fmpz_poly_init(P);lagrange_node(P,F,x,out,n);
    fmpz_fac_ui(z,n-1);for(slong j=0;j<F->length;j++)if(!fmpz_divisible(F->coeffs+j,z))abort();
    fmpz_poly_scalar_divexact_fmpz(F,F,z);fmpz_poly_clear(P);fmpz_clear(z);
}
/* Preserve multiplicities in a univariate factorization, without rational
   long division by each copy of a repeated high-degree factor. */
#include <flint/fmpz_poly_factor.h>
poly **factors_a(poly *v,slong *powers,int *n){
    slong ny;
    fmpz_poly_struct *rows=by_b(v,&ny);
    if(ny!=1)abort();
    fmpz_poly_factor_t f;fmpz_poly_factor_init(f);
    fmpz_poly_factor(f,rows);
    poly **out=malloc(sizeof(*out)*(f->num+1));
    *n=(int)f->num;
    for(slong j=0;j<f->num;j++){
        powers[j]=f->exp[j];out[j]=newpoly();putrow(out[j],f->p+j,0);
        fmpq_one(out[j]->content);fmpq_mpoly_reduce(out[j],ctx);
    }
    fmpz_poly_factor_clear(f);fmpz_poly_clear(rows);flint_free(rows);
    return out;
}

/* Univariate gcd in (Q[a]/L)[b], exported up to a nonzero rational scalar.
   The defining polynomial L is supplied by the rational factorization. */
#include <flint/nf.h>
#include <flint/nf_elem.h>
typedef struct { nf_elem_struct *c; slong n,alloc; } nf_row;
static nf_row nf_read(poly *v,const nf_t field){
    nf_row out;
    fmpz_poly_struct *rows=by_b(v,&out.n);out.alloc=out.n;
    out.c=flint_malloc(sizeof(nf_elem_struct)*out.alloc);
    fmpq_poly_t t;fmpq_poly_init(t);
    for(slong i=0;i<out.n;i++){
        nf_elem_init(out.c+i,field);fmpq_poly_set_fmpz_poly(t,rows+i);
        nf_elem_set_fmpq_poly(out.c+i,t,field);fmpz_poly_clear(rows+i);
    }
    while(out.n && nf_elem_is_zero(out.c+out.n-1,field))out.n--;
    fmpq_poly_clear(t);flint_free(rows);return out;
}
static void nf_drop(nf_row v,const nf_t field){
    for(slong i=0;i<v.alloc;i++)nf_elem_clear(v.c+i,field);
    flint_free(v.c);
}
poly *fibre_gcd(poly *L,poly *u,poly *v){
    slong n;fmpz_poly_struct *l=by_b(L,&n);
    if(n!=1)abort();
    fmpq_poly_t t;fmpq_poly_init(t);fmpq_poly_set_fmpz_poly(t,l);
    nf_t field;nf_init(field,t);
    nf_row U=nf_read(u,field),V=nf_read(v,field);
    nf_elem_t inv,scale,tmp;
    nf_elem_init(inv,field);nf_elem_init(scale,field);nf_elem_init(tmp,field);
    while(V.n){
        nf_elem_inv(inv,V.c+V.n-1,field);
        while(U.n>=V.n){
            slong shift=U.n-V.n;
            nf_elem_mul(scale,U.c+U.n-1,inv,field);
            for(slong j=0;j<V.n;j++){
                nf_elem_mul(tmp,V.c+j,scale,field);
                nf_elem_sub(U.c+j+shift,U.c+j+shift,tmp,field);
            }
            while(U.n && nf_elem_is_zero(U.c+U.n-1,field))U.n--;
        }
        nf_row swap=U;U=V;V=swap;
    }
    poly *out=newpoly();fmpq_t c;fmpq_init(c);
    if(U.n)nf_elem_inv(inv,U.c+U.n-1,field);
    for(slong j=0;j<U.n;j++){
        nf_elem_mul(tmp,inv,U.c+j,field);nf_elem_get_fmpq_poly(t,tmp,field);
        for(slong i=0;i<fmpq_poly_length(t);i++){
            ulong e[2]={(ulong)i,(ulong)j};fmpq_poly_get_coeff_fmpq(c,t,i);
            fmpq_mpoly_set_coeff_fmpq_ui(out,c,e,ctx);
        }
    }
    nf_drop(U,field);nf_drop(V,field);
    nf_elem_clear(inv,field);nf_elem_clear(scale,field);nf_elem_clear(tmp,field);
    nf_clear(field);fmpq_clear(c);fmpq_poly_clear(t);fmpz_poly_clear(l);flint_free(l);
    return out;
}

/* Eliminate the scale from two polynomials with bivariate coefficients. */
poly *scale_resultant(poly **U,slong n,poly **V,slong m){
    fmpq_mpoly_ctx_t tri;fmpq_mpoly_ctx_init(tri,3,ORD_LEX);
    fmpq_mpoly_t F,H,S,T;fmpq_mpoly_init(F,tri);fmpq_mpoly_init(H,tri);
    fmpq_mpoly_init(S,tri);fmpq_mpoly_init(T,tri);
    slong mapping[2]={0,1};fmpq_mpoly_struct *dest[2]={F,H};
    for(slong side=0;side<2;side++){
        slong len=side?m:n;poly **rows=side?V:U;
        for(slong j=0;j<len;j++){
            fmpq_mpoly_compose_fmpq_mpoly_gen(T,rows[j],mapping,ctx,tri);
            fmpq_mpoly_gen(S,2,tri);fmpq_mpoly_pow_ui(S,S,j,tri);
            fmpq_mpoly_mul(T,T,S,tri);fmpq_mpoly_add(dest[side],dest[side],T,tri);
        }
    }
    if(!fmpq_mpoly_resultant(S,F,H,2,tri))abort();
    slong back[3]={0,1,-1};poly *out=newpoly();
    if(fmpq_mpoly_degree_si(S,2,tri)>0)abort();
    fmpq_mpoly_compose_fmpq_mpoly_gen(out,S,back,tri,ctx);
    fmpq_mpoly_clear(F,tri);fmpq_mpoly_clear(H,tri);fmpq_mpoly_clear(S,tri);
    fmpq_mpoly_clear(T,tri);fmpq_mpoly_ctx_clear(tri);return out;
}

/* Integer Kronecker evaluation of a univariate-coefficient resultant.
   Coefficients are the integer polynomials after removing just the two
   complete polynomials' rational contents. Rescaling restores the contents. */
poly *pack_norm(poly *u,poly *v){
    slong m,n;fmpz_poly_struct *x=by_b(u,&m),*y=by_b(v,&n);
    slong d=(m-1)*fmpq_mpoly_degree_si(v,0,ctx)+(n-1)*fmpq_mpoly_degree_si(u,0,ctx);
    fmpz_t sx,sy,z,t,base,bound,half;fmpz_init(sx);fmpz_init(sy);
    fmpz_init(z);fmpz_init(t);fmpz_init(base);fmpz_init(bound);fmpz_init(half);
    for(int side=0;side<2;side++){
        fmpz_poly_struct *rows=side?y:x;slong len=side?n:m;
        for(slong j=0;j<len;j++)for(slong i=0;i<rows[j].length;i++){
            fmpz_abs(t,rows[j].coeffs+i);fmpz_add(side?sy:sx,side?sy:sx,t);
        }
    }
    fmpz_pow_ui(bound,sx,n-1);fmpz_pow_ui(t,sy,m-1);fmpz_mul(bound,bound,t);
    slong bits=fmpz_bits(bound)+1;fmpz_one(base);fmpz_mul_2exp(base,base,bits);
    fmpz_fdiv_q_2exp(half,base,1);
    fmpz_poly_t X,Y,S;fmpz_poly_init(X);fmpz_poly_init(Y);fmpz_poly_init(S);
    for(slong j=0;j<m;j++){fmpz_poly_evaluate_fmpz(t,x+j,base);fmpz_poly_set_coeff_fmpz(X,j,t);}
    for(slong j=0;j<n;j++){fmpz_poly_evaluate_fmpz(t,y+j,base);fmpz_poly_set_coeff_fmpz(Y,j,t);}
    if(X->length!=m||Y->length!=n)abort();
    fmpz_poly_resultant_euclidean(z,X,Y);
    for(slong i=0;i<=d && !fmpz_is_zero(z);i++){
        fmpz_fdiv_r_2exp(t,z,bits);
        if(fmpz_cmp(t,half)>=0)fmpz_sub(t,t,base);
        fmpz_poly_set_coeff_fmpz(S,i,t);fmpz_sub(z,z,t);fmpz_fdiv_q_2exp(z,z,bits);
    }
    if(!fmpz_is_zero(z))abort();
    poly *out=newpoly();putrow(out,S,0);
    fmpq_t cq;fmpq_init(cq);
    fmpq_pow_si(out->content,u->content,n-1);fmpq_pow_si(cq,v->content,m-1);
    fmpq_mul(out->content,out->content,cq);fmpq_mpoly_reduce(out,ctx);fmpq_clear(cq);
    fmpz_clear(sx);fmpz_clear(sy);fmpz_clear(z);fmpz_clear(t);fmpz_clear(base);fmpz_clear(bound);fmpz_clear(half);
    fmpz_poly_clear(X);fmpz_poly_clear(Y);fmpz_poly_clear(S);
    for(slong j=0;j<m;j++)fmpz_poly_clear(x+j);
    for(slong j=0;j<n;j++)fmpz_poly_clear(y+j);flint_free(x);flint_free(y);
    return out;
}

static poly *scale_slice(poly **co,slong n,slong sample,const fmpz_t den){
    /* Substitute b=sample, using b in the output for the scale variable. */
    poly *out=newpoly();fmpz_t d,term,power;fmpz_init(d);fmpz_init(term);fmpz_init(power);
    for(slong i=0;i<n;i++){
        poly *v=co[i];fmpz_divexact(d,den,fmpq_denref(v->content));
        fmpz_mul(d,d,fmpq_numref(v->content));
        for(slong t=0;t<fmpq_mpoly_length(v,ctx);t++){
            ulong e[2];fmpq_mpoly_get_term_exp_ui(e,v,t,ctx);
            fmpz_mpoly_get_term_coeff_fmpz(term,v->zpoly,t,ctx->zctx);
            fmpz_set_si(power,sample);fmpz_pow_ui(power,power,e[1]);
            fmpz_mul(term,term,d);fmpz_mul(term,term,power);
            e[1]=i;fmpz_mpoly_push_term_fmpz_ui(out->zpoly,term,e,ctx->zctx);
        }
    }
    fmpz_mpoly_sort_terms(out->zpoly,ctx->zctx);
    fmpz_mpoly_combine_like_terms(out->zpoly,ctx->zctx);
    fmpq_one(out->content);fmpq_mpoly_reduce(out,ctx);
    fmpz_clear(d);fmpz_clear(term);fmpz_clear(power);return out;
}
poly *grid_norm(poly **F,slong n,poly **H,slong m){
    while(n&&!fmpq_mpoly_length(F[n-1],ctx))n--;
    while(m&&!fmpq_mpoly_length(H[m-1],ctx))m--;
    slong degs[2][2]={{0,0},{0,0}};
    fmpz_t den[2];fmpz_init(den[0]);fmpz_init(den[1]);
    for(int i=0;i<2;i++){
        poly **rows=i?H:F;fmpz_one(den[i]);
        for(slong j=0;j<(i?m:n);j++){
            fmpz_lcm(den[i],den[i],fmpq_denref(rows[j]->content));
            for(int k=0;k<2;k++)degs[i][k]=FLINT_MAX(degs[i][k],fmpq_mpoly_degree_si(rows[j],k,ctx));
        }
    }
    slong da=(m-1)*degs[0][0]+(n-1)*degs[1][0];
    slong N=1+(m-1)*degs[0][1]+(n-1)*degs[1][1];
    fmpz *samples=_fmpz_vec_init(N),*values=_fmpz_vec_init((da+1)*N);
    for(slong trial=0,i=0;i<N;trial++){
        slong z=trial%2?(trial+1)/2:-trial/2;
        poly *u=scale_slice(F,n,z,den[0]),*v=scale_slice(H,m,z,den[1]);
        if(fmpq_mpoly_degree_si(u,1,ctx)==n-1 && fmpq_mpoly_degree_si(v,1,ctx)==m-1){
            poly *r=pack_norm(u,v);
            if(!fmpz_is_one(fmpq_denref(r->content)))abort();
            fmpz_set_si(samples+i,z);
            for(slong t=0;t<fmpq_mpoly_length(r,ctx);t++){
                ulong e[2];fmpq_mpoly_get_term_exp_ui(e,r,t,ctx);
                if(e[0]>da||e[1])abort();fmpz *c=values+e[0]*N+i;
                fmpz_mpoly_get_term_coeff_fmpz(c,r->zpoly,t,ctx->zctx);
                fmpz_mul(c,c,fmpq_numref(r->content));
            }
            clearpoly(r);i++;
        }
        clearpoly(u);clearpoly(v);
    }
    poly *out=newpoly();fmpz_poly_t t;fmpz_poly_init(t);
    for(slong j=0;j<=da;j++){
        fmpz_poly_interpolate_fmpz_vec(t,samples,values+j*N,N);
        for(slong i=0;i<t->length;i++)if(!fmpz_is_zero(t->coeffs+i)){
            ulong e[2]={(ulong)j,(ulong)i};
            fmpz_mpoly_push_term_fmpz_ui(out->zpoly,t->coeffs+i,e,ctx->zctx);
        }
    }
    fmpz_mpoly_sort_terms(out->zpoly,ctx->zctx);
    fmpq_one(out->content);fmpq_mpoly_reduce(out,ctx);
    /* Remove only the nonzero overall rational scalar. */
    if(fmpq_mpoly_length(out,ctx))fmpq_one(out->content);
    _fmpz_vec_clear(samples,N);_fmpz_vec_clear(values,(da+1)*N);
    fmpz_poly_clear(t);fmpz_clear(den[0]);fmpz_clear(den[1]);return out;
}

/* Evaluate v(a,b) at b=x(a) in Q[a]/L, retaining rational contents. */
poly *fibre_eval(poly *L,poly *v,poly *x){
    slong n,m,d;fmpz_poly_struct *l=by_b(L,&d),*s=by_b(v,&n),*z=by_b(x,&m);
    if(d!=1||m>1)abort();
    fmpq_poly_t t;fmpq_poly_init(t);fmpq_poly_set_fmpz_poly(t,l);
    nf_t field;nf_init(field,t);
    nf_elem_t acc,rr,coef;nf_elem_init(acc,field);nf_elem_init(rr,field);nf_elem_init(coef,field);
    nf_elem_zero(acc,field);nf_elem_zero(rr,field);
    if(m){fmpq_poly_set_fmpz_poly(t,z);fmpq_poly_scalar_mul_fmpq(t,t,x->content);
        nf_elem_set_fmpq_poly(rr,t,field);}
    for(slong i=n;i-->0;){
        nf_elem_mul(acc,acc,rr,field);fmpq_poly_set_fmpz_poly(t,s+i);
        nf_elem_set_fmpq_poly(coef,t,field);nf_elem_add(acc,acc,coef,field);
    }
    nf_elem_get_fmpq_poly(t,acc,field);fmpq_poly_scalar_mul_fmpq(t,t,v->content);
    fmpq_t c;fmpq_init(c);poly *out=newpoly();
    for(slong i=0;i<t->length;i++){ulong e[2]={(ulong)i,0};
        fmpq_poly_get_coeff_fmpq(c,t,i);fmpq_mpoly_set_coeff_fmpq_ui(out,c,e,ctx);}
    fmpq_clear(c);fmpq_poly_clear(t);nf_elem_clear(acc,field);nf_elem_clear(rr,field);nf_elem_clear(coef,field);
    nf_clear(field);for(slong i=0;i<n;i++)fmpz_poly_clear(s+i);
    if(m)fmpz_poly_clear(z);fmpz_poly_clear(l);flint_free(z);flint_free(l);flint_free(s);
    return out;
}

poly *deflate_norm(poly *v,poly *w,poly **cand,slong count,slong *mult){
    slong n,m;
    fmpz_poly_struct *x=by_b(v,&n),*y=by_b(w,&m);
    slong D=(m-1)*fmpq_mpoly_degree_si(v,0,ctx)+(n-1)*fmpq_mpoly_degree_si(w,0,ctx);
    slong N=D+1;
    fmpz *t=_fmpz_vec_init(N),*out=_fmpz_vec_init(N);
    fmpz_t z,h;fmpz_init(z);fmpz_init(h);
    fmpz_poly_t X,Y,F;fmpz_poly_init(X);fmpz_poly_init(Y);fmpz_poly_init(F);
    for(slong i=0;i<N;i++){
        fmpz_set_si(t+i,i+64);
        for(slong j=0;j<n;j++){
            fmpz_poly_evaluate_fmpz(z,x+j,t+i);fmpz_poly_set_coeff_fmpz(X,j,z);}
        for(slong j=0;j<m;j++){
            fmpz_poly_evaluate_fmpz(z,y+j,t+i);fmpz_poly_set_coeff_fmpz(Y,j,z);}
        slong dx=fmpz_poly_degree(X),dy=fmpz_poly_degree(Y);
        if(dx<0||dy<0||(dx<n-1&&dy<m-1))continue;
        fmpz_poly_resultant_euclidean(out+i,X,Y);
        if(dx<n-1){fmpz_pow_ui(h,fmpz_poly_lead(Y),n-1-dx);fmpz_mul(out+i,out+i,h);
            if(((n-1-dx)*dy)%2)fmpz_neg(out+i,out+i);}
        if(dy<m-1){fmpz_pow_ui(h,fmpz_poly_lead(X),m-1-dy);fmpz_mul(out+i,out+i,h);}
    }
    poly *p=newpoly();
    fprintf(stdout,"integer resultant evaluations: %ld\n",N);fflush(stdout);
    ulong prime=65537;if(N+64>=prime)abort();
    ulong *xs=flint_malloc(N*sizeof(*xs)),*ys=flint_malloc(N*sizeof(*ys));
    for(slong i=0;i<N;i++){xs[i]=64+i;ys[i]=fmpz_fdiv_ui(out+i,prime);}
    nmod_poly_t image,form;nmod_poly_init(image,prime);nmod_poly_init(form,prime);
    nmod_poly_interpolate_nmod_vec_fast(image,xs,ys,N);
    if(nmod_poly_is_zero(image))abort();
    fmpz_poly_t B,C,P;fmpz_poly_init(B);fmpz_poly_init(C);fmpz_poly_init(P);fmpz_poly_one(B);
    for(slong j=0;j<count;j++){
        slong ny;fmpz_poly_struct *s=by_b(cand[j],&ny);
        if(ny!=1)abort();
        nmod_poly_zero(form);
        for(slong k=0;k<s->length;k++)nmod_poly_set_coeff_ui(form,k,fmpz_fdiv_ui(s->coeffs+k,prime));
        if(form->length!=s->length||form->length<=1)abort();
        mult[j]=nmod_poly_remove(image,form);
        if(mult[j]){fmpz_poly_pow(C,s,mult[j]);fmpz_poly_mul(B,B,C);}
        fmpz_poly_clear(s);flint_free(s);
    }
    slong num=N-fmpz_poly_degree(B);if(num<1)abort();
    fprintf(stdout,"degree bound %ld, predicted divisor degree %ld, quotient bound %ld\n",D,N-num,num-1);fflush(stdout);
    for(slong j=0;j<N;j++){
        fmpz_poly_evaluate_fmpz(z,B,t+j);
        if(fmpz_is_zero(z)||!fmpz_divisible(out+j,z))abort();
        fmpz_divexact(out+j,out+j,z);
    }
    consecutive_interpolate(F,t,out,num);
    for(slong j=num;j<N;j++){
        fmpz_poly_evaluate_fmpz(z,F,t+j);if(!fmpz_equal(z,out+j))abort();
    }
    /* Interpolation in Z is warranted only when its factorial division was
       exact. This is checked inside consecutive_interpolate. */
    fmpz_poly_primitive_part(F,F);putrow(p,F,0);fmpq_one(p->content);fmpq_mpoly_reduce(p,ctx);
    fmpz_poly_clear(B);fmpz_poly_clear(C);fmpz_poly_clear(P);
    nmod_poly_clear(image);nmod_poly_clear(form);flint_free(xs);flint_free(ys);
    _fmpz_vec_clear(t,N);_fmpz_vec_clear(out,N);fmpz_clear(z);fmpz_clear(h);
    fmpz_poly_clear(X);fmpz_poly_clear(Y);fmpz_poly_clear(F);
    for(slong j=0;j<n;j++)fmpz_poly_clear(x+j);
    for(slong j=0;j<m;j++)fmpz_poly_clear(y+j);flint_free(x);flint_free(y);return p;
}

