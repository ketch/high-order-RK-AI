// char_A(tau) from n traces using about 2 sqrt(n) quotient multiplications.
// n < p. Return all n+1 coefficients in ascending powers, monic in Y.
#include <flint/nmod_mat.h>
static E characteristic(const E& tau,int n){
 int b=1;while(b*b<n)b++;
 int count=(n+b-1)/b;
 nmod_mat_t low,high,M;nmod_mat_init(low,b,n,prime);nmod_mat_init(high,n,count,prime);nmod_mat_init(M,b,count,prime);
 E a(1);
 for(int i=0;i<b;i++){
   a=a*tau;
   for(int j=0;j<n;j++)nmod_mat_entry(low,i,j)=nmod_poly_get_coeff_ui(a.p,j);
 }
 E giant(1),sums;
 nmod_poly_power_sums(sums.p,relation,2*n-1);
 for(int i=0;i<count;i++){
   E t,prod;
   nmod_poly_reverse(t.p,giant.p,n);nmod_poly_mul(prod.p,sums.p,t.p);
   for(int j=0;j<n;j++)nmod_mat_entry(high,j,i)=nmod_poly_get_coeff_ui(prod.p,n-1+j);
   if(i+1<count)giant=giant*a;
 }
 nmod_mat_mul(M,low,high);
 vector<ulong> trace(n+1);trace[0]=n;
 for(int i=1;i<=n;i++)trace[i]=nmod_mat_entry(M,(i-1)%b,(i-1)/b);
 nmod_mat_clear(low);nmod_mat_clear(high);nmod_mat_clear(M);
 vector<ulong> coeff(n+1);coeff[n]=1;
 for(int i=1;i<=n;i++){
   ulong h=0;
   for(int j=1;j<=i;j++)h=nmod_add(h,nmod_mul(coeff[n-i+j],trace[j],mod),mod);
   coeff[n-i]=nmod_div(nmod_neg(h,mod),i,mod);
 }
 E pol;for(int i=0;i<=n;i++)nmod_poly_set_coeff_ui(pol.p,i,coeff[i]);
 for(int j:{0,1,-1,23}){
    E w(j);ulong v=nmod_poly_get_coeff_ui(w.p,0);
    assert(nmod_poly_evaluate_nmod(pol.p,v)==norm(w-tau));
 }
 return pol;
}
