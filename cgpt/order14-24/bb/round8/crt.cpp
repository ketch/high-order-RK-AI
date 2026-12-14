#include "sampler.hpp"
#include <gmpxx.h>
static mpz_class coeff[325][421],prod=1;
static void collect(const char*file,ulong P){
 prime=p=P;assert(p>800&&p<(1u<<31)&&n_is_prime(p));m=1;for(int i=0;i<5;i++)m*=2-p*m;m=-m;one=to(1);
 nmod_init(&mod,p);nmod_poly_init(relation,p);nmod_poly_init(rev,p);
 FILE*fp=fopen(file,"r");assert(fp);for(auto&f:raw)f.clear();init(fp);fclose(fp);
 slope=0;degree=324;count=325;
 memcpy(cn,cm,sizeof(cn));
 vector<ulong> ks,vs[325];
 for(ulong k=3;ks.size()<425;k++){
   E e[30];array<vector<u>,30>a;
   for(int i=0;i<30;i++){
     e[i]=by_line(raw[i],k);
     for(int j=e[i].p->length;j-->0;)a[i].push_back(to(e[i].p->coeffs[j]));
   }
   vector<ulong> xs,ys;
   for(u x=2;xs.size()<329&&x<500;x++){
     u z[4];try{grid(a,to(x),z);}catch(Reject){continue;}
     xs.push_back(x);ys.push_back(mul(z[0],1));
   }
   if(xs.size()!=329)continue;
   E g;nmod_poly_interpolate_nmod_vec_fast(g.p,xs.data(),ys.data(),325);
   for(int j=325;j<329;j++)assert(nmod_poly_evaluate_nmod(g.p,xs[j])==ys[j]);
   for(int j=0;j<=324;j++)vs[j].push_back(nmod_poly_get_coeff_ui(g.p,j));
   ks.push_back(k);
 }
 // Scale all polynomial groups to primitive integral tuples.
 u z=power(to(28800),57);
 z=mul(z,power(to(8640),3*(7+2*6)));
 z=mul(z,power(to(120),3*13));
 u ip=inv(to(mpz_fdiv_ui(prod.get_mpz_t(),p)));
 for(int j=0;j<=324;j++){
   E g;nmod_poly_interpolate_nmod_vec_fast(g.p,ks.data(),vs[j].data(),421);
   for(int i=421;i<425;i++)assert(nmod_poly_evaluate_nmod(g.p,ks[i])==vs[j][i]);
   for(int i=0;i<=420;i++){
      auto&v=coeff[j][i];
      u d=sub(mul(nmod_poly_get_coeff_ui(g.p,i),z),mpz_fdiv_ui(v.get_mpz_t(),p));
      mpz_addmul_ui(v.get_mpz_t(),prod.get_mpz_t(),mul(d,ip));
   }
 }
 prod*=p;
 nmod_poly_clear(relation);nmod_poly_clear(rev);
}
int main(int argc,char**argv){
 assert(argc==4||argc==6);
 int n=atoi(argv[2]);ulong P=2000000000;
 if(argc==6){
    FILE*fp=fopen(argv[5],"r");assert(fp);
    for(auto&row:coeff)for(auto&v:row)assert(mpz_inp_str(v.get_mpz_t(),fp,10));
    fclose(fp);
    for(int i=1;i<=atoi(argv[4]);i++){
       P=n_nextprime(P,1);prod*=P;
    }
    for(auto&row:coeff)for(auto&v:row)if(v<0)v+=prod;
 }
 for(int i=1;i<=n;i++){
   P=n_nextprime(P,1);collect(argv[1],P);
   if(i%10==0||i==n){
      mpz_class g=0;ulong h=0;
      for(auto&row:coeff)for(auto&v:row){
        mpz_class a=v;if(2*a>prod)a-=prod;
        h=std::max(h,mpz_sizeinbase(a.get_mpz_t(),2));
        mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),a.get_mpz_t());
      }
      fprintf(stderr,"primes %d M %lu max %lu content %lu time %.2f\n",i,mpz_sizeinbase(prod.get_mpz_t(),2),h,mpz_sizeinbase(g.get_mpz_t(),2),clock()/double(CLOCKS_PER_SEC));
      if(i==n){
        FILE*fp=fopen(argv[3],"w");assert(fp);
        for(auto&row:coeff)for(auto&v:row){
          if(2*v>prod)v-=prod;
          if(mpz_sizeinbase(prod.get_mpz_t(),2)>4800)v/=g;mpz_out_str(fp,10,v.get_mpz_t());fputc('\n',fp);
        }
        assert(!fclose(fp));
      }
   }
 }
}
