/* Zero and pole sections of the fitted characteristic array modulo p, compared with the replayed points.
   Input (stdin): p, then three polynomials, each as "len c0 c1 ...": N0 (row 0 of the charfit array, the zero
   section), Ntop (row 324, the pole section), h (the replayed modulus). Prints degrees, divisibility,
   and the factorization pattern of N0/h and of Ntop. Build: cc -O2 zero_section.c $(pkg-config --cflags --libs flint) */
#include <stdio.h>
#include <stdlib.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
static void rd(nmod_poly_t f){long n;if(scanf("%ld",&n)!=1)abort();for(long i=0;i<n;i++){unsigned long c;if(scanf("%lu",&c)!=1)abort();nmod_poly_set_coeff_ui(f,i,c);}}
static void pattern(const char*tag,nmod_poly_t f){
  nmod_poly_factor_t z;nmod_poly_factor_init(z);nmod_poly_factor(z,f);
  /* histogram of (degree, multiplicity) */
  long tot=0;printf("%s factors (degree x multiplicity):",tag);
  for(long i=0;i<z->num;i++){printf(" %ldx%ld",nmod_poly_degree(z->p+i),(long)z->exp[i]);tot+=nmod_poly_degree(z->p+i)*z->exp[i];}
  printf("  [total %ld]\n",tot);
  for(long i=0;i<z->num;i++)if(nmod_poly_degree(z->p+i)<=2){
    printf("  low-degree factor (monic, ascending coefficients) mult %ld:",(long)z->exp[i]);
    for(long j=0;j<=nmod_poly_degree(z->p+i);j++)printf(" %lu",nmod_poly_get_coeff_ui(z->p+i,j));printf("\n");}
  nmod_poly_factor_clear(z);
}
int main(void){
  unsigned long p;if(scanf("%lu",&p)!=1)abort();
  nmod_poly_t n0,nt,h,q,r,g;nmod_poly_init(n0,p);nmod_poly_init(nt,p);nmod_poly_init(h,p);
  nmod_poly_init(q,p);nmod_poly_init(r,p);nmod_poly_init(g,p);
  rd(n0);rd(nt);rd(h);
  printf("deg N0 %ld  deg Ntop %ld  deg h %ld\n",nmod_poly_degree(n0),nmod_poly_degree(nt),nmod_poly_degree(h));
  nmod_poly_divrem(q,r,n0,h);
  printf("h divides N0: %s\n",nmod_poly_is_zero(r)?"yes":"NO");
  if(!nmod_poly_is_zero(r))return 1;
  nmod_poly_gcd(g,q,h);printf("deg gcd(N0/h, h) %ld\n",nmod_poly_degree(g));
  nmod_poly_gcd(g,n0,nt);printf("deg gcd(N0, Ntop) %ld\n",nmod_poly_degree(g));
  nmod_poly_gcd(g,h,nt);printf("deg gcd(h, Ntop) %ld\n",nmod_poly_degree(g));
  printf("deg N0/h %ld\n",nmod_poly_degree(q));
  pattern("N0/h",q);
  {nmod_poly_factor_t z;nmod_poly_factor_init(z);nmod_poly_factor_squarefree(z,nt);
   printf("Ntop squarefree parts (degree x multiplicity):");
   for(long i=0;i<z->num;i++)printf(" %ldx%ld",nmod_poly_degree(z->p+i),(long)z->exp[i]);printf("\n");nmod_poly_factor_clear(z);}
  nmod_poly_gcd(g,n0,nt);pattern("gcd(N0,Ntop)",g);
  return 0;
}
