// Test proposed identities in stripes of rows on one rational fibre.
// The supplied derivative-scaled fibre is independently proved by fibre.cpp.
#include "arith.hpp"
#include <flint/fmpz_vec.h>
using Z=PolyQ;
static void check(const Curve&C,const Z*v,const char*dir,int i,int a,int b){
 FILE*fp=fopen(path(dir,i).c_str(),"r");assert(fp);
 int pos,d;assert(fscanf(fp,"%d%d",&pos,&d)==2&&pos>=0&&pos<648&&d==(i<31?53:54));
 fmpz_t pow,t;fmpz_init_set_ui(pow,1);fmpz_init(t);
 fmpz *row=_fmpz_vec_init(648);
 for(int l=0;l<=d;l++){
    for(int j=0;j<648;j++){
      assert(fmpz_fread(fp,t)>0);
      fmpz_mul_si(row+j,row+j,b);fmpz_addmul(row+j,pow,t);
    }
    fmpz_mul_si(pow,pow,a);
 }
 int extra;assert(fscanf(fp,"%d",&extra)==EOF);fclose(fp);fmpz_clear(pow);fmpz_clear(t);
 Z r[2];
 for(int l=0;l<2;l++)for(int j=0;j<18;j++){
    Z q;
    for(int k=0;k<18;k++)fmpq_poly_set_coeff_fmpz(q.f,k,row+324*l+18*j+k);
    r[l]=r[l]+q*v[j+23];
 }
 _fmpz_vec_clear(row,648);
 Z test=r[0]*v[0]-r[1]*v[6];
 assert(C.zero(test));
 // Corrupt the coefficient of 1 by the constant 1 and reject.
 if(i==0)assert(!C.zero(test+v[0]*v[0]));
}
int main(int argc,char**argv){
 assert(argc==9);int a=atoi(argv[2]),b=atoi(argv[3]),start=atoi(argv[6]),end=atoi(argv[7]);
 assert(start>=0&&start<end&&end<=324);
 Curve C(argv[1],a,b);FILE*fp=fopen(argv[4],"r");assert(fp);Z v[41];
 for(auto&x:v)x=readblock(fp);
 fclose(fp);
 if(std::string(argv[8])=="control"){
   // Hidden low-rank relation with no trace term is not assumed. A positive
   // control uses v*tau=tau*v. The negative control below is never a multiple.
   assert(C.zero(v[0]*v[6]-v[6]*v[0]));assert(!C.zero(v[0]*v[0]));
   Z q;fmpz_t t;fmpz_init(t);
   for(int j=0;j<18;j++){
     fmpz_ui_pow_ui(t,2,atoi(argv[5])-j);fmpz_sub_ui(t,t,271*j+1);fmpq_poly_set_coeff_fmpz(q.f,j,t);
   }
   fmpz_clear(t);Z r=0;
   for(int i=0;i<18;i++)r=r+q*v[i+23];
   Z all;fmpq_poly_set_fmpz_poly(all.f,C.C);
   // A nontrivial long quotient, then perturb one coefficient.
   Z f=(r*v[6])*all;
   assert(C.zero(f)&&!C.zero(f+1));progress("large integer row controls");return 0;
 }
 assert(std::string(argv[8])=="test");
 for(int i=start;i<end;i++)check(C,v,argv[5],i,a,b);
 printf("verified %d/%d rows [%d,%d)\n",a,b,start,end);progress("rows");
}
