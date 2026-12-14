/* Fixed-degree scalar resultants, via a rectangular integer interpolation grid. */
#include "../interior/poly.c"
typedef struct {slong n; fmpz_poly_struct *row; fmpz *at_x;} scalar_grid;
static scalar_grid prepare(poly *v,const fmpz_t den){
    scalar_grid g;g.row=by_b(v,&g.n);g.at_x=_fmpz_vec_init(g.n);
    fmpz_t u;fmpz_init(u);fmpz_divexact(u,den,fmpq_denref(v->content));fmpz_mul(u,u,fmpq_numref(v->content));
    for(slong j=0;j<g.n;j++)fmpz_poly_scalar_mul_fmpz(g.row+j,g.row+j,u);
    fmpz_clear(u);return g;
}
static void dispose(scalar_grid v){
    for(slong j=0;j<v.n;j++)fmpz_poly_clear(v.row+j);
    flint_free(v.row);_fmpz_vec_clear(v.at_x,v.n);
}
static void specialize_x(scalar_grid g,const fmpz_t x){
    for(slong j=0;j<g.n;j++)fmpz_poly_evaluate_fmpz(g.at_x+j,g.row+j,x);
}
static void specialize_y(fmpz_poly_t u,scalar_grid *v,slong len,const fmpz_t y){
    fmpz_t z;fmpz_init(z);
    for(slong i=0;i<len;i++){
        _fmpz_poly_evaluate_fmpz(z,v[i].at_x,v[i].n,y);fmpz_poly_set_coeff_fmpz(u,i,z);
    }
    fmpz_clear(z);
}
poly *exact_grid(poly **F,slong nf,poly **H,slong nh){
    slong m=nf-1,n=nh-1,bound[2]={0,0};
    scalar_grid *v[2];fmpz_t den[2];fmpz_init(den[0]);fmpz_init(den[1]);
    for(int j=0;j<2;j++){
        slong deg[2]={0,0},num=j?nh:nf;
        poly **co=j?H:F;v[j]=flint_malloc(num*sizeof(scalar_grid));fmpz_one(den[j]);
        for(slong i=0;i<num;i++){
            fmpz_lcm(den[j],den[j],fmpq_denref(co[i]->content));
            for(int l=0;l<2;l++)deg[l]=FLINT_MAX(deg[l],fmpq_mpoly_degree_si(co[i],l,ctx));
        }
        for(int l=0;l<2;l++)bound[l]+=(j?m:n)*deg[l];
        for(slong i=0;i<num;i++)v[j][i]=prepare(co[i],den[j]);
    }
    slong nx=bound[0]+1,ny=bound[1]+1;
    fmpz *xs=_fmpz_vec_init(nx),*ys=_fmpz_vec_init(ny),*vals=_fmpz_vec_init(nx*ny),*local=_fmpz_vec_init(ny);
    fmpz_poly_t f,h,inter;fmpz_poly_init(f);fmpz_poly_init(h);fmpz_poly_init(inter);
    fmpz_t z;fmpz_init(z);
    for(slong j=0;j<ny;j++)fmpz_set_si(ys+j,j-ny/2);
    for(slong i=0;i<nx;i++){
        fmpz_set_si(xs+i,i-nx/2);
        for(slong j=0;j<nf;j++)specialize_x(v[0][j],xs+i);
        for(slong j=0;j<nh;j++)specialize_x(v[1][j],xs+i);
        for(slong j=0;j<ny;j++){
            specialize_y(f,v[0],nf,ys+j);specialize_y(h,v[1],nh,ys+j);
            slong p=f->length-1,q=h->length-1;
            if(p<0 || q<0 || (p<m && q<n)){fmpz_zero(local+j);continue;}
            fmpz_poly_resultant_euclidean(local+j,f,h);
            if(p<m){fmpz_pow_ui(z,fmpz_poly_lead(h),m-p);fmpz_mul(local+j,local+j,z);if(((m-p)*q)%2)fmpz_neg(local+j,local+j);}
            if(q<n){fmpz_pow_ui(z,fmpz_poly_lead(f),n-q);fmpz_mul(local+j,local+j,z);}
        }
        consecutive_interpolate(inter,ys,local,ny);
        for(slong j=0;j<ny;j++)fmpz_poly_get_coeff_fmpz(vals+j*nx+i,inter,j);
    }
    poly *out=newpoly();
    for(slong j=0;j<ny;j++){
        consecutive_interpolate(inter,xs,vals+j*nx,nx);
        for(slong i=0;i<inter->length;i++)if(!fmpz_is_zero(inter->coeffs+i)){
            ulong e[2]={(ulong)i,(ulong)j};fmpz_mpoly_push_term_fmpz_ui(out->zpoly,inter->coeffs+i,e,ctx->zctx);}
    }
    for(int j=0;j<2;j++){
        for(slong i=0;i<(j?nh:nf);i++)dispose(v[j][i]);flint_free(v[j]);
    }
    fmpz_mpoly_sort_terms(out->zpoly,ctx->zctx);fmpq_one(out->content);
    fmpz_pow_ui(z,den[0],n);fmpz_pow_ui(den[0],den[1],m);
    fmpz_mul(fmpq_denref(out->content),z,den[0]);fmpq_mpoly_reduce(out,ctx);
    _fmpz_vec_clear(xs,nx);_fmpz_vec_clear(ys,ny);_fmpz_vec_clear(vals,nx*ny);_fmpz_vec_clear(local,ny);
    fmpz_clear(z);fmpz_clear(den[0]);fmpz_clear(den[1]);fmpz_poly_clear(f);fmpz_poly_clear(h);fmpz_poly_clear(inter);
    return out;
}
/* Recover a base-field coordinate. Work with primitive univariate integer
   parts so that a possibly very large common scalar is cancelled at the end. */
poly *field_ratio(poly *mod,poly *num,poly *den){
    slong n,m,d;fmpz_poly_struct *L=by_b(mod,&d),*x=by_b(num,&n),*y=by_b(den,&m);
    if(d!=1||m!=1||n!=1)abort();
    fmpq_poly_t X,Y,M,G,U,V,P;
    fmpq_poly_init(X);fmpq_poly_init(Y);fmpq_poly_init(M);fmpq_poly_init(G);
    fmpq_poly_init(U);fmpq_poly_init(V);fmpq_poly_init(P);
    fmpq_poly_set_fmpz_poly(X,x);fmpq_poly_set_fmpz_poly(Y,y);fmpq_poly_set_fmpz_poly(M,L);
    fmpq_poly_xgcd(G,U,V,Y,M);if(!fmpq_poly_is_one(G))abort();
    fmpq_poly_mul(P,U,X);fmpq_poly_rem(P,P,M);poly *out=newpoly();
    fmpz_poly_t rr;fmpz_poly_init(rr);fmpq_poly_get_numerator(rr,P);putrow(out,rr,0);
    fmpq_t scale;fmpq_init(scale);fmpq_div(scale,num->content,den->content);
    fmpq_set_fmpz_frac(out->content,fmpq_numref(scale),fmpq_denref(scale));
    fmpz_mul(fmpq_denref(out->content),fmpq_denref(out->content),fmpq_poly_denref(P));
    fmpq_canonicalise(out->content);fmpq_mpoly_reduce(out,ctx);
    fmpq_clear(scale);fmpz_poly_clear(rr);
    fmpq_poly_clear(X);fmpq_poly_clear(Y);fmpq_poly_clear(M);fmpq_poly_clear(G);
    fmpq_poly_clear(U);fmpq_poly_clear(V);fmpq_poly_clear(P);
    fmpz_poly_clear(L);fmpz_poly_clear(x);fmpz_poly_clear(y);flint_free(L);flint_free(x);flint_free(y);
    return out;
}
