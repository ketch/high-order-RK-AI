#include <flint/fmpq.h>
// All polynomial products in X are ordinary products, without reduction.
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <string>
#include <iostream>
#include <numeric>
#include <algorithm>
struct PolyQ{
 fmpq_poly_t f;
 PolyQ(long a=0){fmpq_poly_init(f);fmpq_poly_set_si(f,a);}
 PolyQ(PolyQ&&a) noexcept{fmpq_poly_init(f);fmpq_poly_swap(f,a.f);}
 PolyQ(const PolyQ&a){fmpq_poly_init(f);fmpq_poly_set(f,a.f);}
 PolyQ&operator=(PolyQ a){fmpq_poly_swap(f,a.f);return *this;}
 ~PolyQ(){fmpq_poly_clear(f);}
 int degree()const{return f->length-1;}
};
static PolyQ operator*(const PolyQ&x,const PolyQ&y){PolyQ z;fmpq_poly_mul(z.f,x.f,y.f);return z;}
static PolyQ operator+(const PolyQ&x,const PolyQ&y){PolyQ z;fmpq_poly_add(z.f,x.f,y.f);return z;}
static PolyQ operator-(const PolyQ&x,const PolyQ&y){PolyQ z;fmpq_poly_sub(z.f,x.f,y.f);return z;}
static PolyQ operator-(const PolyQ&x){PolyQ z;fmpq_poly_neg(z.f,x.f);return z;}
static PolyQ operator*(long n,const PolyQ&x){PolyQ z;fmpq_poly_scalar_mul_si(z.f,x.f,n);return z;}
static bool same(const PolyQ&x,const PolyQ&y){return fmpq_poly_equal(x.f,y.f);}
static PolyQ readblock(FILE*fp){
 PolyQ v;fmpz_t d;fmpz_init(d);fmpz_poly_t a;fmpz_poly_init(a);
 assert(fmpz_fread(fp,d)>0&&fmpz_sgn(d)>0&&fmpz_poly_fread(fp,a)>0&&a->length<=324);
 fmpq_poly_set_fmpz_poly(v.f,a);fmpq_poly_scalar_div_fmpz(v.f,v.f,d);
 fmpz_poly_clear(a);fmpz_clear(d);return v;
}
static void homogenize(fmpz_t out,FILE*fp,int d,long a,long b){
 fmpz_t pow,x;fmpz_init_set_ui(pow,1);fmpz_init(x);fmpz_zero(out);
 for(int i=0;i<=d;i++){
    assert(fmpz_fread(fp,x)>0);
    fmpz_mul_si(out,out,b);fmpz_addmul(out,pow,x);fmpz_mul_si(pow,pow,a);
 }
 fmpz_clear(pow);fmpz_clear(x);
}
struct Curve{
 fmpz_poly_t C;
 Curve(const char*file,int a,int b){
    assert(b>0&&std::gcd(a,b)==1);
    FILE*fp=fopen(file,"r");assert(fp);fmpz_poly_init(C);fmpz_t x;fmpz_init(x);
    for(int i=0;i<=324;i++){homogenize(x,fp,420,a,b);fmpz_poly_set_coeff_fmpz(C,i,x);}
    fclose(fp);fmpz_clear(x);assert(C->length==325);
    fmpz_poly_primitive_part(C,C);
 }
 ~Curve(){fmpz_poly_clear(C);}
 bool zero(const PolyQ& x)const{
   if(!x.f->length)return true;
   fmpz_poly_t q;fmpz_poly_init(q);
   fmpz_poly_struct a; a.coeffs=x.f->coeffs; a.alloc=x.f->alloc; a.length=x.f->length;
   bool ok=fmpz_poly_divides(q,&a,C);
   fmpz_poly_clear(q);return ok;
 }
};
static void progress(const char*msg){fprintf(stderr,"%s %.2f s\n",msg,double(clock())/CLOCKS_PER_SEC);}
static std::string path(const std::string &base,int i){return base+"/integer-"+std::to_string(i);}

