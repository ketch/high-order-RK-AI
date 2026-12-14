/* Differentiate the separating characteristic polynomial in each coordinate. */
#include <flint/nmod_poly.h>
void coordinate(const ulong *raw,ulong p,ulong *out){
 nmod_poly_t m,d,v,s;
 nmod_poly_init(m,p);nmod_poly_init(d,p);nmod_poly_init(v,p);nmod_poly_init(s,p);
 for(int j=0;j<40;j++){nmod_poly_set_coeff_ui(m,j,raw[j]);out[j]=raw[j];}
 nmod_poly_set_coeff_ui(m,40,1);nmod_poly_derivative(d,m);
 for(int i=1;i<11;i++){
  for(int j=0;j<40;j++)nmod_poly_set_coeff_ui(v,j,raw[40*i+j]);
  nmod_poly_mulmod(s,d,v,m);
  for(int j=0;j<40;j++)out[40*i+j]=nmod_poly_get_coeff_ui(s,j);
 }
 nmod_poly_clear(m);nmod_poly_clear(d);nmod_poly_clear(v);nmod_poly_clear(s);
}
