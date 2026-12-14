#include <flint/nmod_poly.h>
int gg(ulong*a,long n,ulong*b,long m){nmod_poly_t x,y;nmod_poly_init(x,1000003);nmod_poly_init(y,1000003);for(int i=0;i<n;i++)nmod_poly_set_coeff_ui(x,i,a[i]);for(int i=0;i<m;i++)nmod_poly_set_coeff_ui(y,i,b[i]);nmod_poly_gcd(x,x,y);int d=nmod_poly_degree(x);nmod_poly_clear(x);nmod_poly_clear(y);return d;}
