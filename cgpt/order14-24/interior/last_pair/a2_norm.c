/* Small prime-field matrices for evaluating the central finite-algebra norm. */
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/flint.h>

static void import_words(nmod_mat_t a, const ulong *src) {
    for(slong i=0;i<a->r;i++)
        for(slong j=0;j<a->c;j++) nmod_mat_entry(a,i,j)=src[i*a->c+j];
}

ulong hyper_det(const ulong *src, ulong p) {
    nmod_mat_t m; nmod_mat_init(m,70,70,p); import_words(m,src);
    ulong res=nmod_mat_det(m); nmod_mat_clear(m); return res;
}

/* rows = [T(56); A(h)(70); A(yh)(70); A(f_i/h_f*h), A(g_j/h_g*h)].
   Output a monic degree-40 relation and ten coordinate vectors in powers of y.
   The ten known sections are removed by their exact generic annihilator. */
int fibre(const ulong *rows,const ulong *constant_roots,ulong p,ulong *out) {
    nmod_mat_t D,inv,lift,num,Y;
    nmod_mat_init(D,126,126,p); import_words(D,rows);
    nmod_mat_init(inv,126,126,p);
    int success=nmod_mat_inv(inv,D);
    if(!success) goto clear_D;
    nmod_mat_window_init(lift,inv,0,56,126,126);
    nmod_mat_init(num,70,126,p); import_words(num,rows+126*126);
    nmod_mat_init(Y,70,70,p); nmod_mat_mul(Y,num,lift);
    ulong v[70],next[70],lifted[126];
    for(int j=0;j<70;j++) v[j]=(j+1)*(j+3)%p;
    for(int j=0;j<10;j++) for(int e=0;e<=j/2;e++) {
        nmod_mat_mul_nmod_vec(next,Y,v,70);
        for(int k=0;k<70;k++) v[k]=nmod_sub(next[k],nmod_mul(constant_roots[j],v[k],Y->mod),Y->mod);
    }
    nmod_mat_mul_nmod_vec(lifted,lift,v,70);
    nmod_mat_t aug; nmod_mat_init(aug,70,51,p);
    for(int j=0;j<=40;j++) {
        for(int k=0;k<70;k++) nmod_mat_entry(aug,k,j)=v[k];
        nmod_mat_mul_nmod_vec(next,Y,v,70);
        for(int k=0;k<70;k++) v[k]=next[k];
    }
    for(int i=0;i<10;i++) {
        import_words(num,rows+(196+i*70)*126);
        nmod_mat_mul_nmod_vec(next,num,lifted,126);
        for(int k=0;k<70;k++) nmod_mat_entry(aug,k,41+i)=next[k];
    }
    success=nmod_mat_rref(aug)==40;
    for(int i=0;success && i<40;i++)
        for(int j=0;j<40;j++) if(nmod_mat_entry(aug,i,j)!=(i==j)){success=0;break;}
    if(success) for(int j=0;j<11;j++) for(int i=0;i<40;i++) {
        ulong a=nmod_mat_entry(aug,i,40+j);
        out[j*40+i]=j==0?nmod_neg(a,aug->mod):a;
    }
    if(success) {
        for(int j=0;j<10;j++) {
            ulong value=1;
            for(int i=39;i>=0;i--)
                value=nmod_add(nmod_mul(value,constant_roots[j],aug->mod),out[i],aug->mod);
            if(value==0){success=-1;break;}
        }
    }
    nmod_mat_clear(aug); nmod_mat_clear(Y); nmod_mat_clear(num); nmod_mat_window_clear(lift);
clear_D:
    nmod_mat_clear(inv); nmod_mat_clear(D); return success;
}

ulong poly_norm(const nmod_poly_t modulus,const nmod_poly_t value) {
    return nmod_poly_resultant(modulus,value);
}
void interpolate(const ulong *xs,const ulong *ys,slong n,ulong p,ulong *co) {
    nmod_poly_t poly; nmod_poly_init(poly,p);
    nmod_poly_interpolate_nmod_vec_fast(poly,xs,ys,n);
    for(slong j=0;j<n;j++) co[j]=nmod_poly_get_coeff_ui(poly,j);
    nmod_poly_clear(poly);
}

/* Compare two monic gcds up to scaling of the proposed polynomial. */
int compare_gcd(const ulong *x,const ulong *y,slong n,const ulong *target,slong m,ulong p) {
    nmod_poly_t a,b,g,h;
    nmod_poly_init(a,p);nmod_poly_init(b,p);nmod_poly_init(g,p);nmod_poly_init(h,p);
    for(slong i=0;i<n;i++) {
        nmod_poly_set_coeff_ui(a,i,x[i]);nmod_poly_set_coeff_ui(b,i,y[i]);
    }
    for(slong i=0;i<m;i++)nmod_poly_set_coeff_ui(h,i,target[i]);
    nmod_poly_make_monic(h,h);
    nmod_poly_gcd(g,a,b);
    int equal=nmod_poly_equal(g,h);
    nmod_poly_clear(a);nmod_poly_clear(b);nmod_poly_clear(g);nmod_poly_clear(h);return equal;
}
