#include <flint/fmpq.h>
#include <flint/fmpz.h>
// Arithmetic in a varying simple algebraic extension of Q.
#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_poly.h>
#include <vector>
#include <map>
#include <array>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <numeric>
#include <ctime>
using namespace std;
struct F {
 fmpq_poly_t x;
 F(long n=0){fmpq_poly_init(x);if(n)fmpq_poly_set_si(x,n);}
 F(const F&b){fmpq_poly_init(x);fmpq_poly_set(x,b.x);}
 F(F&&b)noexcept{fmpq_poly_init(x);fmpq_poly_swap(x,b.x);}
 ~F(){fmpq_poly_clear(x);}
 F&operator=(F b){fmpq_poly_swap(x,b.x);return *this;}
 explicit operator bool()const{return x->length;}
 int deg()const{return x->length-1;}
};
static F h;
static F red(F a){if(a.deg()>=h.deg())fmpq_poly_rem(a.x,a.x,h.x);return a;}
static F gen(){F a;fmpq_poly_set_coeff_si(a.x,1,1);return red(a);}
static F operator+(const F&a,const F&b){F c;fmpq_poly_add(c.x,a.x,b.x);return c;}
static F operator-(const F&a,const F&b){F c;fmpq_poly_sub(c.x,a.x,b.x);return c;}
static F operator-(const F&a){F c;fmpq_poly_neg(c.x,a.x);return c;}
static F operator*(const F&a,const F&b){F c;if(a&&b)fmpq_poly_mul(c.x,a.x,b.x);return red(std::move(c));}
static F inverse(const F&a){F c,v,g;assert(a);fmpq_poly_xgcd(g.x,c.x,v.x,a.x,h.x);assert(fmpq_poly_is_one(g.x));return c;}
static F operator/(const F&a,const F&b){return a*inverse(b);}
static F power(F x,int n){
 if(n<0)return power(inverse(x),-n);
 F a(1);for(;n;n>>=1){if(n&1)a=a*x;if(n>1)x=x*x;}return a;
}
static F change(const F&a,const F&z){
 if(a.deg()<1)return a;
 F c;
 // Horner on the numerator, then divide once.
 for(int i=a.deg();i>=0;i--){
    F b;fmpq_poly_set_fmpz(b.x,a.x->coeffs+i);c=c*z+b;
 }
 fmpq_poly_scalar_div_fmpz(c.x,c.x,a.x->den);return c;
}
ostream&operator<<(ostream&o,const F&a){
 char*s=fmpq_poly_get_str_pretty(a.x,"x");o<<s;flint_free(s);return o;
}
using Poly=vector<F>;
static void trim(Poly&v){while(!v.empty()&&!v.back())v.pop_back();}
static Poly monic(Poly v){
 trim(v);if(v.empty())return v;
 F a=inverse(v.back());for(auto&b:v)b=b*a;return v;
}
static Poly divrem(Poly a,const Poly&b,bool quotient=false){
 Poly q(a.size());assert(!b.empty());F t=inverse(b.back());
 while(a.size()>=b.size()){
   int j=a.size()-b.size();F u=a.back()*t;q[j]=u;
   for(int i=0;i<b.size();i++)a[i+j]=a[i+j]-u*b[i];
   trim(a);
 }
 if(quotient){assert(a.empty());trim(q);return q;}
 return a;
}
static Poly gcdp(Poly a,Poly b){
 while(!b.empty()){Poly r=divrem(a,b);a=std::move(b);b=std::move(r);}
 return monic(std::move(a));
}
struct Extension{F eq,z,x;int mult;};
// Factor over h by changing to a separating linear form X + s Z.
static vector<Extension> factors(Poly q){
 q=monic(q);int d=q.size()-1;assert(d>=1);
 if(d==1)return {{h,gen(),-q[0],1}};
 Poly de;for(int i=1;i<=d;i++)de.push_back(i*q[i]);
 Poly repeated=gcdp(q,de);
 if(repeated.size()>1){
    auto f=factors(divrem(q,repeated,true));F saved=h;
    for(auto&u:f){
      h=u.eq;
      while(repeated.size()>1){
        F v;
        for(int j=int(repeated.size())-1;j>=0;j--)v=v*u.x+change(repeated[j],u.z);
        if(v)break;
        u.mult++;
        Poly der;for(int j=1;j<repeated.size();j++)der.push_back(j*change(repeated[j],u.z));
        Poly cur=der;
        while(cur.size()>1){
          F r;for(int j=int(cur.size())-1;j>=0;j--)r=r*u.x+cur[j];
          if(r)break;
          u.mult++;Poly b;for(int j=1;j<cur.size();j++)b.push_back(j*cur[j]);cur=std::move(b);
        }
        break;
      }
    }
    h=saved;return f;
 }
 int l=h.deg(),n=d*l;F old=h;
 fmpq_mat_t a,r;fmpq_mat_init(a,n,n+2);fmpq_mat_init(r,n,n+2);
 for(int s=0;;s++){
   assert(s<100);
   Poly v(d);v[0]=1;F z=gen(),b=s*z;
   for(int i=0;i<=n;i++){
      for(int j=0;j<d;j++)for(int k=0;k<l;k++)fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(a,l*j+k,i),v[j].x,k);
      Poly u(d);
      for(int j=0;j<d;j++)u[j]=v[j]*b+(j?v[j-1]:F(0))-v.back()*q[j];
      v=std::move(u);
   }
   for(int k=0;k<l;k++)fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(a,k,n+1),z.x,k);
   fmpq_mat_rref(r,a);
   if(!fmpq_is_one(fmpq_mat_entry(r,n-1,n-1)))continue;
   F eq,zmap;
   for(int k=0;k<n;k++){
      if(!fmpq_is_one(fmpq_mat_entry(r,k,k)))goto retry;
      fmpq_poly_set_coeff_fmpq(eq.x,k,fmpq_mat_entry(r,k,n));
      fmpq_poly_set_coeff_fmpq(zmap.x,k,fmpq_mat_entry(r,k,n+1));
   }
   fmpq_poly_set_coeff_si(eq.x,n,-1);
   {
    fmpz_poly_t num;fmpz_poly_init(num);fmpq_poly_get_numerator(num,eq.x);
    fmpz_poly_factor_t fac;fmpz_poly_factor_init(fac);fmpz_poly_factor(fac,num);
    vector<Extension>out;
    for(int i=0;i<fac->num;i++){
       assert(fac->exp[i]==1);fmpq_poly_set_fmpz_poly(h.x,fac->p+i);
       F zz=red(zmap),xx=gen()-s*zz;
       assert(!change(old,zz));F t;for(int j=d;j>=0;j--)t=t*xx+change(q[j],zz);assert(!t);
       out.push_back({h,zz,xx,1});
    }
    h=old;fmpz_poly_factor_clear(fac);fmpz_poly_clear(num);
    fmpq_mat_clear(a);fmpq_mat_clear(r);return out;
   }
   retry:;
 }
}
static void rational(){fmpq_poly_zero(h.x);fmpq_poly_set_coeff_si(h.x,1,1);}

