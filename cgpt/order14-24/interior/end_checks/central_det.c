#include <stdio.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly_factor.h>
/* Coefficients of each row are in the degree-five monomial basis. */
int main(int argc,char **argv){
    if(argc!=2 && argc!=4)return 1;
    FILE *fp=fopen(argv[1],"r");if(!fp)return 1;
    const slong n=126,d=70;
    fmpz_mat_t a,b,m;fmpz_mat_init(a,n,n);fmpz_mat_init(b,n,n);fmpz_mat_init(m,n,n);
    for(int k=0;k<2;k++)for(slong i=0;i<n;i++)for(slong j=0;j<n;j++){
        if(!fmpz_fread(fp,fmpz_mat_entry(k?b:a,i,j)))return 2;
    }
    fclose(fp);
    if(argc==4){
        fmpz_t u,v,den;fmpz_init(u);fmpz_init(v);fmpz_init(den);
        fmpz_set_str(u,argv[2],10);fmpz_set_str(v,argv[3],10);
        fmpz_mat_scalar_mul_fmpz(m,a,v);fmpz_mat_scalar_addmul_fmpz(m,b,u);
        slong rank=fmpz_mat_rref(m,den,m);
        printf("%ld",rank);
        for(slong i=0;i<rank;i++){
            slong col=-1;
            for(slong j=0;j<n;j++)if(!fmpz_is_zero(fmpz_mat_entry(m,i,j))){
                if(col>=0){col=-1;break;}col=j;
            }
            if(col>=0)printf(" %ld",col);
        }
        puts("");return 0;
    }
    fmpz *ts=_fmpz_vec_init(d+1),*ys=_fmpz_vec_init(d+1);
    for(slong t=0;t<=d;t++){
        fmpz_set_ui(ts+t,t);
        for(slong i=0;i<n;i++)for(slong j=0;j<n;j++){
            fmpz *v=fmpz_mat_entry(m,i,j);fmpz_set(v,fmpz_mat_entry(a,i,j));
            if(i>=56)fmpz_addmul_ui(v,fmpz_mat_entry(b,i,j),t);
        }
        fmpz_mat_det(ys+t,m);
    }
    fmpz_poly_t p;fmpz_poly_init(p);fmpz_poly_interpolate_fmpz_vec(p,ts,ys,d+1);
    if(fmpz_poly_degree(p)!=d)return 3;
    fmpz_poly_primitive_part(p,p);
    fmpz_poly_factor_t fs;fmpz_poly_factor_init(fs);fmpz_poly_factor(fs,p);
    for(slong i=0;i<fs->num;i++){
        printf("%ld ",fs->exp[i]);fmpz_poly_print_pretty(fs->p+i,"a");puts("");
    }
    fmpz_poly_factor_clear(fs);fmpz_poly_clear(p);fmpz_mat_clear(m);
    fmpz_mat_clear(a);fmpz_mat_clear(b);_fmpz_vec_clear(ts,d+1);_fmpz_vec_clear(ys,d+1);
    return 0;
}
/* Literal rational row-space membership for boundary target monomials. */
