/* Reflected trace in a fibre algebra F_p[x]/C. All rejected pivots are reported. */
#include <flint/nmod_poly.h>
#include <flint/nmod.h>
#include <flint/fmpz.h>
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cassert>
#include <cstdio>
#include <cstdlib>
using std::array;using std::vector;
static ulong prime;
static nmod_t mod;
static nmod_poly_t relation,rev;
struct E {
    nmod_poly_t p;
    E(long n=0){nmod_poly_init(p,prime);if(n)nmod_poly_set_coeff_ui(p,0,n>=0?n%prime:(prime-(-n)%prime)%prime);}
    E(const E& other){nmod_poly_init(p,prime);nmod_poly_set(p,other.p);}
    E(E&& other) noexcept{nmod_poly_init(p,prime);nmod_poly_swap(p,other.p);}
    E& operator=(E other){nmod_poly_swap(p,other.p);return *this;}
    ~E(){nmod_poly_clear(p);}
    explicit operator bool()const{return p->length>0;}
};
E operator+(const E& u,const E& v){E r;nmod_poly_add(r.p,u.p,v.p);return r;}
E operator-(const E& u,const E& v){E r;nmod_poly_sub(r.p,u.p,v.p);return r;}
E operator*(const E& u,const E& v){E r;nmod_poly_mulmod_preinv(r.p,u.p,v.p,relation,rev);return r;}
E scale(const E& a,ulong c){E r;nmod_poly_scalar_mul_nmod(r.p,a.p,c);return r;}
E inverse(const E& a){E r;if(!nmod_poly_invmod(r.p,a.p,relation))throw std::domain_error("nonunit");return r;}
using Scalar=ulong;
static ulong div_int(ulong x,int n){return nmod_div(x,n,mod);}
static ulong mul_int(ulong x,int n){return nmod_mul(x,n,mod);}
#include "operators.hpp"
struct Term {int i,j;ulong coeff;};
using Poly=vector<Term>;
static array<Poly,11> forms;
static ulong pairing_inverse[6][6];
static ulong read_rat(FILE *fp){
    fmpz_t a,b;fmpz_init(a);fmpz_init(b);assert(fmpz_fread(fp,a)>0&&fmpz_fread(fp,b)>0);
    ulong t=nmod_div(fmpz_fdiv_ui(a,prime),fmpz_fdiv_ui(b,prime),mod);fmpz_clear(a);fmpz_clear(b);return t;
}
static void load(FILE* fp){
    for(auto& f:forms){int n;assert(fscanf(fp,"%d",&n)==1);for(int k=0;k<n;k++){
        int i,j;assert(fscanf(fp,"%d%d",&i,&j)==2);f.push_back({i,j,read_rat(fp)});
    }}for(auto& row:pairing_inverse)for(auto& x:row)x=read_rat(fp);
    for(int i=0;i<9;i++)for(int j=0;j<9;j++){
        ulong g=nmod_inv(i+j+1,mod);for(int l=1;l<=i;l++)g=nmod_div(nmod_mul(g,l,mod),l+j,mod);gram[i][j]=g;
    }inv56=nmod_inv(56,mod);
}
static E slice(const Poly& f,const vector<ulong>& powers){
    E r;for(auto t:f){ulong s=nmod_poly_get_coeff_ui(r.p,t.j);
        nmod_poly_set_coeff_ui(r.p,t.j,nmod_add(s,nmod_mul(powers[t.i],t.coeff,mod),mod));
    }return r;
}
static void install(const E& m){
    nmod_poly_make_monic(relation,m.p);nmod_poly_reverse(rev,relation,relation->length);nmod_poly_inv_series(rev,rev,relation->length);
}
static ulong norm(const E& v){return nmod_poly_resultant(relation,v.p);}
static bool reciprocal_mode;
static void sample(ulong D){
    int max_i=0,max_j=0;
    for(const auto& p:forms)for(auto t:p)max_i=std::max(max_i,t.i);
    for(auto t:forms[0])max_j=std::max(max_j,t.j);
    vector<ulong> powers(max_i+1,1);for(int i=1;i<=max_i;i++)powers[i]=nmod_mul(powers[i-1],D,mod);
    E m=slice(forms[0],powers);if(nmod_poly_degree(m.p)!=max_j)throw std::domain_error("degree");
    install(m);
    E a[10];for(int i=0;i<10;i++){E h=slice(forms[i+1],powers);nmod_poly_rem(a[i].p,h.p,relation);}
    E c=a[0]*inverse(a[1]),T=a[2]*inverse(a[3]),z=E(1)-c*T;
    Vec f;E power(1);
    for(int j=0;j<6;j++){
        E moment=a[4+j]*power;for(int i=0;i<6;i++)f[i+1]=f[i+1]+scale(moment,pairing_inverse[i][j]);
        power=power*c;
    }
    Output out=reflected(f,z);E X;nmod_poly_set_coeff_ui(X.p,1,1);
    E iv=inverse(out.trace),sums;
    if(reciprocal_mode){
        E derivative;nmod_poly_derivative(derivative.p,m.p);
        E value=derivative*iv;
        printf("%lu",D);
        for(int j=0;j<max_j;j++)printf(" %lu",nmod_poly_get_coeff_ui(value.p,j));
        puts("");return;
    }
    nmod_poly_power_sums(sums.p,relation,max_j);
    auto trace=[&](const E& elt){ulong r=0;for(int j=0;j<elt.p->length;j++)
        r=nmod_add(r,nmod_mul(elt.p->coeffs[j],nmod_poly_get_coeff_ui(sums.p,j),mod),mod);return r;};
    printf("%lu",D);
    for(int i=0;i<=max_j;i++)printf(" %lu",norm(out.trace+E(i)));
    printf(" %lu %lu %lu",trace(iv),trace(X*iv),trace(c*iv));
    puts("");
}
int main(int argc,char**argv){
    assert(argc==5||argc==6);reciprocal_mode=(argc==6);prime=strtoul(argv[2],nullptr,10);nmod_init(&mod,prime);
    nmod_poly_init(relation,prime);nmod_poly_init(rev,prime);
    FILE* fp=fopen(argv[1],"r");assert(fp);load(fp);fclose(fp);
    int reject=0;for(int i=atoi(argv[3]);i<atoi(argv[4]);i++){try{sample(i);}catch(const std::domain_error&){reject++;}}
    fprintf(stderr,"skipped %d\n",reject);nmod_poly_clear(relation);nmod_poly_clear(rev);
}
