#include <stdio.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
/* The five w-dependent forms appear in at most 70 minors each. */
int main(int argc,char **argv){
    if(argc!=2)return 1;
    FILE *fp=fopen(argv[1],"r");if(!fp)return 1;
    const slong n=126,d=350;
    fmpz_mat_t v[6];
    for(int k=0;k<6;k++){
        fmpz_mat_init(v[k],n,n);
        for(slong i=0;i<n;i++)for(slong j=0;j<n;j++)
            if(!fmpz_fread(fp,fmpz_mat_entry(v[k],i,j)))return 2;
    }
    fclose(fp);
    fmpz *xs=_fmpz_vec_init(d+1),*ys=_fmpz_vec_init(d+1);
    /* All six input matrices are forward differences at zero. */
    for(slong k=0;k<=d;k++){
        fmpz_set_ui(xs+k,k);fmpz_mat_det(ys+k,v[0]);
        for(int i=0;i<5;i++)fmpz_mat_add(v[i],v[i],v[i+1]);
    }
    fmpz_poly_t p;fmpz_poly_init(p);fmpz_poly_interpolate_fmpz_vec(p,xs,ys,d+1);
    if(fmpz_poly_is_zero(p))return 3;
    fmpz_poly_primitive_part(p,p);fmpz_poly_print_pretty(p,"a");puts("");
    _fmpz_vec_clear(xs,d+1);_fmpz_vec_clear(ys,d+1);fmpz_poly_clear(p);
    for(int k=0;k<6;k++)fmpz_mat_clear(v[k]);
    return 0;
}
