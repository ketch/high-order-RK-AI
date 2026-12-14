/* Verify all evaluations of the fixed-degree norm modulo the proposed
   rational moving-degree bound. The upper bound sets the interpolation length. */
#include "../poly.c"
long verify_shape_degree(poly *v,poly *w,poly *fixed,slong expected){
    slong ny,nw,ng;
    fmpz_poly_struct *rows=by_b(v,&ny),*test=by_b(w,&nw),*g=by_b(fixed,&ng);
    if(ng!=1)abort();
    slong bound=(ny-1)*fmpq_mpoly_degree_si(w,0,ctx)+(nw-1)*fmpq_mpoly_degree_si(v,0,ctx);
    fmpz_poly_t X,Y,P;fmpz_poly_init(X);fmpz_poly_init(Y);fmpz_poly_init(P);
    fmpz_t t,z,h,r;fmpz_init(t);fmpz_init(z);fmpz_init(h);fmpz_init(r);
    slong samples=expected+1;
    fmpz *xx=_fmpz_vec_init(samples),*yy=_fmpz_vec_init(samples);
    for(slong i=0;i<=bound;i++){
        fmpz_set_si(t,64+i);
        for(slong j=0;j<ny;j++){fmpz_poly_evaluate_fmpz(z,rows+j,t);fmpz_poly_set_coeff_fmpz(X,j,z);}
        for(slong j=0;j<nw;j++){fmpz_poly_evaluate_fmpz(z,test+j,t);fmpz_poly_set_coeff_fmpz(Y,j,z);}
        slong dx=X->length-1,dy=Y->length-1;
        if(dx<0||dy<0||(dx<ny-1&&dy<nw-1))fmpz_zero(r);
        else{
            fmpz_poly_resultant_euclidean(r,X,Y);
            if(dx<ny-1){
                fmpz_pow_ui(z,fmpz_poly_lead(Y),ny-1-dx);fmpz_mul(r,r,z);
                if(((ny-1-dx)*dy)%2)fmpz_neg(r,r);}
            if(dy<nw-1){fmpz_pow_ui(z,fmpz_poly_lead(X),nw-1-dy);fmpz_mul(r,r,z);}
        }
        fmpz_poly_evaluate_fmpz(h,g,t);
        if(fmpz_is_zero(h)||!fmpz_divisible(r,h))abort();
        fmpz_divexact(r,r,h);
        if(i<samples){
            fmpz_set(xx+i,t);fmpz_set(yy+i,r);
            if(i+1==samples)consecutive_interpolate(P,xx,yy,samples);
        }else {fmpz_poly_evaluate_fmpz(z,P,t);if(!fmpz_equal(r,z))abort();}
    }
    slong got=P->length-1;
    if(got+fmpz_poly_degree(g)>bound)abort();
    fmpz_clear(t);fmpz_clear(z);fmpz_clear(h);fmpz_clear(r);
    fmpz_poly_clear(X);fmpz_poly_clear(Y);fmpz_poly_clear(P);
    _fmpz_vec_clear(xx,samples);_fmpz_vec_clear(yy,samples);
    for(slong j=0;j<ny;j++)fmpz_poly_clear(rows+j);
    for(slong j=0;j<nw;j++)fmpz_poly_clear(test+j);
    fmpz_poly_clear(g);flint_free(rows);flint_free(test);flint_free(g);
    return got;
}
