#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <cstdio>
#include <cassert>
int main(int argc,char**argv){
 int p=1000003;
 if(argc>1)p=atoi(argv[1]);
 int n;
 while(scanf("%d",&n)==1){
   nmod_poly_t g;nmod_poly_init(g,p);
   for(int i=0;i<n;i++){ulong t;assert(scanf("%lu",&t)==1);nmod_poly_set_coeff_ui(g,i,t);}
   nmod_poly_factor_t a;nmod_poly_factor_init(a);nmod_poly_factor_squarefree(a,g);
   for(int i=0;i<a->num;i++){
      printf("%ld %ld ",a->exp[i],nmod_poly_degree(a->p+i));nmod_poly_print_pretty(a->p+i,"k");puts("");
   }puts("END");nmod_poly_factor_clear(a);nmod_poly_clear(g);
 }
}
