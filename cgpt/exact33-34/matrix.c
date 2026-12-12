/* Native dense operations for the interval contraction. All input entries are Arb balls. */
#include "../../realization/checks/orders20_23_exact/ballc.c"

static void copy_matrix(arb_mat_t mat, X **values, long m, long n)
{
    for (long i=0; i<m; i++)
        for (long j=0; j<n; j++)
            arb_set(arb_mat_entry(mat,i,j),values[i*n+j]->v);
}
static void export_matrix(X **out, const arb_mat_t mat)
{
    long n=arb_mat_ncols(mat);
    for (long i=0; i<arb_mat_nrows(mat); i++)
        for (long j=0; j<n; j++) {
            X *z=nw(1);
            arb_set(z->v,arb_mat_entry(mat,i,j));
            out[i*n+j]=z;
        }
}
int inverse_mid(X **out,X **values,long n)
{
    arb_mat_t a,b; arb_mat_init(a,n,n); arb_mat_init(b,n,n);
    copy_matrix(a,values,n,n);
    int ok=arb_mat_approx_inv(b,a,prec);
    if (ok) {
        for(long i=0;i<n;i++) for(long j=0;j<n;j++) mag_zero(arb_radref(arb_mat_entry(b,i,j)));
        export_matrix(out,b);
    }
    arb_mat_clear(a); arb_mat_clear(b); return ok;
}
X *inverse_defect(X **y,X **jac,long n)
{
    arb_mat_t a,b,c; arb_mat_init(a,n,n);arb_mat_init(b,n,n);arb_mat_init(c,n,n);
    copy_matrix(a,y,n,n);copy_matrix(b,jac,n,n);arb_mat_mul(c,a,b,prec);
    for(long i=0;i<n;i++) arb_sub_ui(arb_mat_entry(c,i,i),arb_mat_entry(c,i,i),1,prec);
    mag_t norm;mag_init(norm);arb_mat_bound_inf_norm(norm,c);
    X *z=nw(1);arf_set_mag(arb_midref(z->v),norm);mag_clear(norm);
    arb_mat_clear(a);arb_mat_clear(b);arb_mat_clear(c);return z;
}
double approx_value(X *a) { return arf_get_d(arb_midref(a->v),ARF_RND_NEAR); }

/* Complete-pivot elimination selects columns only. The contraction checks the result. */
void slice_columns(long *ids, X **values,long m,long n)
{
    arb_mat_t M; arb_mat_init(M,m,n); copy_matrix(M,values,m,n);
    arb_t scale,fac; arb_init(scale);arb_init(fac);
    for(long j=0;j<n;j++) ids[j]=j;
    for(long i=0;i<m;i++) {
        long col=0;
        for(long j=0;j<n;j++) {
            midm(arb_mat_entry(M,i,j));
            if(arf_cmpabs(arb_midref(arb_mat_entry(M,i,j)),arb_midref(arb_mat_entry(M,i,col)))>0) col=j;
        }
        arb_set(scale,arb_mat_entry(M,i,col));
        if(arb_is_zero(scale)) abort();
        for(long j=0;j<n;j++) {arb_div(arb_mat_entry(M,i,j),arb_mat_entry(M,i,j),scale,256);midm(arb_mat_entry(M,i,j));}
    }
    for(long k=0;k<m;k++) {
        long ii=k,jj=k;
        for(long i=k;i<m;i++) for(long j=k;j<n;j++)
            if(arf_cmpabs(arb_midref(arb_mat_entry(M,i,j)),arb_midref(arb_mat_entry(M,ii,jj)))>0) {ii=i;jj=j;}
        arb_mat_swap_rows(M,NULL,k,ii); for(long i=0;i<m;i++) arb_swap(arb_mat_entry(M,i,k),arb_mat_entry(M,i,jj));
        long t=ids[k]; ids[k]=ids[jj]; ids[jj]=t;
        for(long i=k+1;i<m;i++) {
            if(arb_is_zero(arb_mat_entry(M,i,k)))continue;
            arb_div(fac,arb_mat_entry(M,i,k),arb_mat_entry(M,k,k),256);midm(fac);
            for(long j=k+1;j<n;j++) {
                arb_submul(arb_mat_entry(M,i,j),fac,arb_mat_entry(M,k,j),256);
                midm(arb_mat_entry(M,i,j));
            }
        }
    }
    arb_clear(scale);arb_clear(fac);arb_mat_clear(M);
}
