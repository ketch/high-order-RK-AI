// Cross-check every coefficient of the primitive integer discriminant
// up to a common scalar with a new FLINT interpolation at 1,000,003.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <cassert>
#include <cstdio>
#include <vector>
#include <array>
#include <algorithm>
int main(int argc,char **argv){
 FILE *src=fopen(argv[1],"r"),*out=fopen(argv[2],"r");assert(src&&out);
 const ulong p=1000003;
 struct Term{int i,j;ulong v;};
 std::vector<Term> terms;
 int n;assert(fscanf(src,"%d",&n)==1);fmpz_t v,d;fmpz_init(v);fmpz_init(d);
 for(int k=0;k<n;k++){
  int i,j;assert(fscanf(src,"%d%d",&i,&j)==2);
  assert(fmpz_fread(src,v)>0&&fmpz_fread(src,d)>0&&fmpz_is_one(d));
  terms.push_back({i,j,fmpz_fdiv_ui(v,p)});
 }
 fmpz_poly_t F;fmpz_poly_init(F);assert(fmpz_poly_fread(out,F));
 nmod_poly_t f,g,h,t;nmod_poly_init(f,p);nmod_poly_init(g,p);nmod_poly_init(h,p);nmod_poly_init(t,p);
 std::vector<ulong> x,y;
 for(ulong a=2;x.size()<9631;a++){
  std::array<ulong,91> pw;pw[0]=1;for(int i=1;i<=90;i++)pw[i]=pw[i-1]*a%p;
  ulong co[55]={};for(auto z:terms)co[z.j]+=pw[z.i]*z.v;
  for(int j=0;j<=54;j++)nmod_poly_set_coeff_ui(f,j,co[j]%p);
  if(nmod_poly_degree(f)!=54)continue;
  nmod_poly_derivative(g,f);x.push_back(a);y.push_back(nmod_poly_resultant(f,g));
 }
 nmod_poly_interpolate_nmod_vec_fast(h,x.data(),y.data(),x.size());
 fmpz_poly_get_nmod_poly(t,F);assert(nmod_poly_degree(h)==9305&&nmod_poly_degree(t)==9305);
 nmod_poly_make_monic(t,t);nmod_poly_make_monic(h,h);assert(nmod_poly_equal(t,h));
 puts("Independent FLINT resultant interpolation at p=1000003 matches in every coefficient.");
}
