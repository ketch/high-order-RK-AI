// Checker A copy of cgpt/order14-24/bb/round5/exact.cpp (unchanged apart from the marked print block); compile
// with -I pointing to bb/round5. Prints tau, c, T as polynomials in D modulo C(a0,D) for each fibre that passed the unit tests.
#include <gmpxx.h>
#include <flint/nf_elem.h>
#include <flint/fmpq_poly.h>
#include <numeric>
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <iostream>
using std::array;using std::vector;
static nf_t field;
struct E{
 nf_elem_t p;
 E(long n=0){nf_elem_init(p,field);nf_elem_set_si(p,n,field);}
 E(const E&o){nf_elem_init(p,field);nf_elem_set(p,o.p,field);}
 E(E&&o) noexcept{nf_elem_init(p,field);nf_elem_swap(p,o.p,field);}
 E& operator=(E o){nf_elem_swap(p,o.p,field);return *this;}
 ~E(){nf_elem_clear(p,field);}
 explicit operator bool()const{return !nf_elem_is_zero(p,field);}
};
using Scalar=mpq_class;
E operator+(const E&a,const E&b){E r;nf_elem_add(r.p,a.p,b.p,field);return r;}
E operator-(const E&a,const E&b){E r;nf_elem_sub(r.p,a.p,b.p,field);return r;}
E operator*(const E&a,const E&b){E r;nf_elem_mul(r.p,a.p,b.p,field);return r;}
E inverse(const E&a){E r;if(!_nf_elem_invertible_check(const_cast<nf_elem_struct*>(a.p),field))throw std::domain_error("nonunit");nf_elem_inv(r.p,a.p,field);return r;}
E scale(const E&a,const Scalar& b){fmpq_t q;fmpq_init(q);fmpq_set_mpq(q,b.get_mpq_t());E r;nf_elem_scalar_mul_fmpq(r.p,a.p,q,field);fmpq_clear(q);return r;}
Scalar div_int(const Scalar&a,int n){return a/n;}
Scalar mul_int(const Scalar&a,int n){return a*n;}
#include "operators.hpp"
struct Term{int i,j;Scalar c;};
static array<vector<Term>,11> forms;
static Scalar I[6][6];
static void slice(fmpq_poly_t r,int k,const vector<Scalar>&pow){
 vector<Scalar> co;
 for(auto &t:forms[k]){if(co.size()<=t.j)co.resize(t.j+1);co[t.j]+=pow[t.i]*t.c;}
 fmpq_t q;fmpq_init(q);fmpq_poly_zero(r);for(int j=0;j<co.size();j++){fmpq_set_mpq(q,co[j].get_mpq_t());fmpq_poly_set_coeff_fmpq(r,j,q);}fmpq_clear(q);
}
// Evaluate the homogeneous form q^d F(u/q) with integer arithmetic.
static mpq_class evaluate(const vector<mpz_class>& f, const vector<mpz_class>& qpow, long u){
 mpz_class a=f.back();
 for(int j=(int)f.size()-2;j>=0;j--)a=a*u+f[j]*qpow[f.size()-1-j];
 mpq_class v(a,qpow[f.size()-1]);v.canonicalize();return v;
}
static vector<vector<mpz_class>> cert;
static int sheets, maxpow, width;
static bool sample(long u,long q){
 Scalar D(u,q);
 vector<Scalar> pow(maxpow+1,1);for(int i=1;i<pow.size();i++)pow[i]=pow[i-1]*D;
 fmpq_poly_t r,der,g,base;fmpq_poly_init(r);fmpq_poly_init(der);fmpq_poly_init(g);fmpq_poly_init(base);
 slice(base,0,pow);fmpq_poly_derivative(der,base);fmpq_poly_gcd(g,base,der);
 bool ok=fmpq_poly_degree(base)==sheets && fmpq_poly_degree(g)==0;
 if(ok){
   nf_init(field,base);
   try{
     E a[10];for(int i=0;i<10;i++){slice(r,i+1,pow);nf_elem_set_fmpq_poly(a[i].p,r,field);}
     E c=a[0]*inverse(a[1]),T=a[2]*inverse(a[3]),z=E(1)-c*T;
     Vec f;E power(1);
     for(int j=0;j<6;j++){E moment=a[j+4]*power;for(int i=0;i<6;i++)f[i+1]=f[i+1]+scale(moment,I[i][j]);power=power*c;}
     Output out=reflected(f,z);
     if(out.free[0]!=5||out.free[1]!=6)throw std::domain_error("fixed pivot");
     { // checker A addition: print the trace, c and T of each fibre that passed all unit tests
       fmpq_poly_t w;fmpq_poly_init(w);
       const E* items[3]={&out.trace,&c,&T};const char* names[3]={"TAU","C","T"};
       for(int k=0;k<3;k++){nf_elem_get_fmpq_poly(w,items[k]->p,field);char* str=fmpq_poly_get_str(w);
         std::cout<<names[k]<<" "<<u<<"/"<<q<<" "<<str<<std::endl;flint_free(str);}
       fmpq_poly_clear(w);
     }
     if(!cert.empty()){
     vector<mpz_class> qp(width,1);for(int j=1;j<width;j++)qp[j]=qp[j-1]*q;
     E ct,U;nf_elem_set_fmpq_poly(ct.p,der,field);
     Scalar H=evaluate(cert[0],qp,u);
     fmpq_poly_zero(r);fmpq_t v;fmpq_init(v);
     for(int j=0;j<sheets;j++){
       Scalar a=evaluate(cert[j+1],qp,u);fmpq_set_mpq(v,a.get_mpq_t());fmpq_poly_set_coeff_fmpq(r,j,v);
     }
     fmpq_clear(v);nf_elem_set_fmpq_poly(U.p,r,field);
     if(out.trace*U-scale(ct,H))throw std::runtime_error("nonzero exact identity residual");
     }
   }catch(const std::domain_error&){ok=false;}
   nf_clear(field);
 }
 fmpq_poly_clear(r);fmpq_poly_clear(der);fmpq_poly_clear(g);fmpq_poly_clear(base);return ok;
}
int main(int argc,char**argv){
 std::ifstream in(argv[1]);for(auto&f:forms){int n;in>>n;for(int k=0;k<n;k++){int i,j;mpz_class a,b;in>>i>>j>>a>>b;f.push_back({i,j,Scalar(a,b)});}}
 for(auto &row:I)for(auto &q:row){mpz_class a,b;in>>a>>b;q=Scalar(a,b);}
 for(int i=0;i<9;i++)for(int j=0;j<9;j++){Scalar g(1,i+j+1);for(int k=1;k<=i;k++)g=g*k/(k+j);gram[i][j]=g;}
 inv56=Scalar(1,56);
 for(auto& t:forms[0])sheets=std::max(sheets,t.j);
 for(auto& row:forms)for(auto&t:row)maxpow=std::max(maxpow,t.i);
 if(std::string(argv[2])!="pilot"){
     std::ifstream file(argv[2]);std::string line;
     while(std::getline(file,line)){
         std::istringstream linein(line);mpz_class c;vector<mpz_class> row;
         while(linein>>c)row.push_back(c);
         if(row.empty())throw std::runtime_error("empty coefficient row");
         width=std::max(width,(int)row.size());cert.push_back(row);
     }
     assert(cert.size()==sheets+1);
 }
 int lo=atoi(argv[3]),hi=atoi(argv[4]),index=0,good=0;
 for(long m=1;index<hi;m++)for(long v=1;v<=m && index<hi;v++){
   if(std::gcd(m,v)!=1)continue;
   for(auto uv:{std::make_pair(m,v),std::make_pair(v,m)}){
     if(index>=hi)break;
     if(m==v)continue;
     for(long sign:{1L,-1L}){
       if(index>=hi)break;
       long u=sign*uv.first,q=uv.second;
       if(index++<lo)continue;
       if(sample(u,q))good++;
       else std::cout<<"skipped "<<u<<"/"<<q<<std::endl;
     }
   }
 }
 std::cout<<(cert.empty()?"pilot fibre range ":"exact fibre range ")<<lo<<" "<<hi<<" good "<<good<<" geometric zeros "<<sheets*good<<std::endl;
}
