#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
/* Interpolate a determinant from integral entrywise forward differences. */
int main(int argc,char **argv){
    if(argc!=5)return 1;
    FILE *fp=fopen(argv[1],"r");if(!fp)return 1;
    const slong n=atol(argv[2]),d=atol(argv[3]),e=atol(argv[4]);
    if(n<1||n>126||e<0||e>12||d<0||d>1000)return 1;
    fmpz_mat_t v[13];
    for(int k=0;k<=e;k++){
        fmpz_mat_init(v[k],n,n);
        for(slong i=0;i<n;i++)for(slong j=0;j<n;j++)
            if(!fmpz_fread(fp,fmpz_mat_entry(v[k],i,j)))return 2;
    }
    fclose(fp);
    fmpz *xs=_fmpz_vec_init(d+1),*ys=_fmpz_vec_init(d+1);
    /* The input matrices are forward differences at zero. */
    for(slong k=0;k<=d;k++){
        fmpz_set_ui(xs+k,k);fmpz_mat_det(ys+k,v[0]);
        for(int i=0;i<e;i++)fmpz_mat_add(v[i],v[i],v[i+1]);
    }
    fmpz_poly_t p;fmpz_poly_init(p);fmpz_poly_interpolate_fmpz_vec(p,xs,ys,d+1);
    if(fmpz_poly_is_zero(p))return 3;
    fmpz_poly_primitive_part(p,p);fmpz_poly_print_pretty(p,"a");puts("");
    _fmpz_vec_clear(xs,d+1);_fmpz_vec_clear(ys,d+1);fmpz_poly_clear(p);
    for(int k=0;k<=e;k++)fmpz_mat_clear(v[k]);
    return 0;
}
