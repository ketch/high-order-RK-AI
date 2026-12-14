/* Verify rank one of multiplication by U on the degree-422 fibre.
   All identities are checked by exact divisibility in Z[D]. */
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <cassert>
#include <array>
#include <cstdio>
struct ZP {
 fmpz_poly_t f;
 ZP(){fmpz_poly_init(f);} ZP(const ZP&v){fmpz_poly_init(f);fmpz_poly_set(f,v.f);}
 ~ZP(){fmpz_poly_clear(f);}
};
ZP operator*(const ZP&a,const ZP&b){ZP r;fmpz_poly_mul(r.f,a.f,b.f);return r;}
ZP operator-(const ZP&a,const ZP&b){ZP r;fmpz_poly_sub(r.f,a.f,b.f);return r;}
int main(int argc,char**argv){
 FILE *s=fopen(argv[1],"r"),*q=fopen(argv[2],"r"),*f=fopen(argv[3],"r");assert(s&&q&&f);
 std::array<ZP,19>C;std::array<ZP,18>U;ZP h,den,num,tmp;
 fmpz_t v,d;fmpz_init(v);fmpz_init(d);
 int n,i,j;assert(fscanf(s,"%d",&n)==1);
 for(int k=0;k<n;k++){assert(fscanf(s,"%d%d",&i,&j)==2);assert(fmpz_fread(s,v)>0&&fmpz_fread(s,d)>0&&fmpz_is_one(d));fmpz_poly_set_coeff_fmpz(C[j].f,i,v);}
 for(i=0;i<440;i++)assert(fmpz_fread(q,v)>0);
 for(auto& row:U)for(i=0;i<478;i++){assert(fmpz_fread(q,v)>0);fmpz_poly_set_coeff_fmpz(row.f,i,v);}
 do {assert(fscanf(f,"%d",&i)==1);assert(fmpz_poly_fread(f,h.f));}while(fmpz_poly_degree(h.f)!=422);
 ZP top=C[18]*U[16]-C[17]*U[17],bot=C[18]*U[17],zero;
 assert(!fmpz_poly_divides(tmp.f,bot.f,h.f));
 for(j=0;j<18;j++){
    ZP eq=U[17]*(C[18]*(j?U[j-1]:zero)-C[j]*U[17])-top*U[j];
    assert(fmpz_poly_divides(tmp.f,eq.f,h.f));
 }
 puts("[X] (T-t)U=0 on the degree-422 base, with nonzero denominator of t; 18 integer divisibilities.");
 fmpz_clear(v);fmpz_clear(d);fclose(s);fclose(q);fclose(f);
}
