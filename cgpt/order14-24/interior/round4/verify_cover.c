/* Verify the integer bivariate divisibility identities for the moving central cover. */
#include <flint/fmpz.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <flint/fmpz_mpoly.h>
int main(int argc,char **argv){
 fmpz_mpoly_ctx_t c;fmpz_mpoly_ctx_init(c,2,ORD_LEX);
 fmpz_mpoly_struct A[12];fmpz_mpoly_t z,q,w,y,s,t,d,l,h;
 fmpz_mpoly_t *tmp[]={&z,&q,&w,&y,&s,&t,&d,&l,&h};
 for(int i=0;i<9;i++)fmpz_mpoly_init(*tmp[i],c);
 fmpz_t v;fmpz_init(v);ulong exponent[2];
 FILE* fp=fopen(argv[1],"r");assert(fp);int which=atoi(argv[2]);
 for(int k=0;k<12;k++){
  int n,m;assert(fscanf(fp,"%d%d",&n,&m)==2);fmpz_mpoly_init(A+k,c);
  for(int j=0;j<n;j++)for(int i=0;i<m;i++){
   assert(fmpz_fread(fp,v)>0);
   if(!fmpz_is_zero(v)){exponent[0]=j;exponent[1]=i;fmpz_mpoly_push_term_fmpz_ui(A+k,v,exponent,c);}
  }fmpz_mpoly_sort_terms(A+k,c);
 }
 fmpz_mpoly_gen(y,0,c);fmpz_mpoly_gen(w,1,c);
 fmpz_mpoly_derivative(d,A,0,c);
 if(which<0){
  long h0[]={1,3,-4,7,13},y0[]={5,-2,9,4,-7};
  for(int k=0;k<3;k++){
   fmpz_mpoly_zero(s,c);for(int i=0;i<5;i++){
    fmpz_mpoly_scalar_mul_si(z,A+i+(k==2?6:1),k==1?y0[i]:h0[i],c);fmpz_mpoly_add(s,s,z,c);}
   if(k==0)fmpz_mpoly_sub(s,s,d,c);
   else{fmpz_mpoly_mul(z,d,k==1?y:A+11,c);fmpz_mpoly_sub(s,s,z,c);}
   assert(fmpz_mpoly_divides(q,s,A,c));
  }
  printf("[X] affine normalizations of both shapes and separating coordinate identities\n");
 }else{
  for(int j=0;j<=which;j++){
   fmpz_mpoly_zero(s,c);for(int k=0;k<2;k++){
    for(int i=0;i<5;i++){
     fmpz_mpoly_zero(l,c);
     for(int b=0;b<5;b++){
      assert(fmpz_fread(fp,v)>0);if(j==which){
       fmpz_mpoly_scalar_mul_fmpz(z,A+b+1,v,c);fmpz_mpoly_add(l,l,z,c);}
     }
     if(j==which){fmpz_mpoly_mul(t,l,A+i+6,c);if(k)fmpz_mpoly_mul(t,t,w,c);fmpz_mpoly_add(s,s,t,c);}
    }
   }
  }
  fmpz_zero(v);for(slong j=0;j<A->length;j++)fmpz_gcd(v,v,A->coeffs+j);
  fmpz_mpoly_scalar_divexact_fmpz(A,A,v,c);
  assert(fmpz_mpoly_divides(q,s,A,c));
  printf("[X] central equation %d has zero remainder on the reconstructed degree-40 curve\n",which+1);
 }
 fclose(fp);for(int i=0;i<12;i++)fmpz_mpoly_clear(A+i,c);for(int i=0;i<9;i++)fmpz_mpoly_clear(*tmp[i],c);fmpz_clear(v);fmpz_mpoly_ctx_clear(c);return 0;
}
