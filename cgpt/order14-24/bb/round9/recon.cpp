// Reconstruct rational coordinate blocks with a common denominator.
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>
#include <cstdio>
#include <ctime>
#include <cassert>
#include <vector>
#include <set>
#include <string>
using namespace std;
int main(int argc,char**argv){
 assert(argc==5||argc==6);const int n=atoi(argv[2])-4,blocks=atoi(argv[3]),W=324*blocks;
 assert(n>=3&&blocks>=23);FILE*fp=fopen(argv[1],"rb");assert(fp);
 vector<ulong> p(n+4),r(n+4);set<ulong>S;vector<unsigned> raw((n+4)*W);
 for(int i=0;i<n+4;i++){
    unsigned a;assert(fread(&a,4,1,fp)==1&&n_is_prime(a)&&S.insert(a).second);p[i]=a;
    assert(fread(raw.data()+size_t(i)*W,4,W,fp)==W);
 }
 fclose(fp);bool probeOnly=string(argv[4])=="-";
 FILE*out=probeOnly?nullptr:fopen(argv[4],"w");assert(probeOnly||out);
 fmpz_comb_t comb;fmpz_comb_temp_t t;fmpz_comb_init(comb,p.data(),n);fmpz_comb_temp_init(t,comb);
 fmpz_t m,D,x,y,z,a,b;fmpz_init_set_ui(m,1);fmpz_init(D);fmpz_init(x);fmpz_init(y);fmpz_init(z);fmpz_init(a);fmpz_init(b);
 for(int i=0;i<n;i++)fmpz_mul_ui(m,m,p[i]);
 printf("%ld bits\n",fmpz_bits(m));
 // A probe gets the same number of training primes as the complete lift.
 for(int k=(argc==6?atoi(argv[5]):0);k<blocks;k++){
    fmpz_one(D);fmpz_poly_t v;fmpz_poly_init(v);bool ok=true;
    for(int j=0;j<(probeOnly?1:324);j++){
       for(int i=0;i<n+4;i++){r[i]=raw[i*size_t(W)+324*k+j];assert(r[i]<p[i]);}
       fmpz_multi_CRT_ui(x,r.data(),comb,t,0);fmpz_mul(y,D,x);fmpz_smod(y,y,m);
       auto check=[&](fmpz_t f,fmpz_t g){
         for(int i=n;i<n+4;i++)if(fmpz_fdiv_ui(f,p[i])!=fmpz_fdiv_ui(g,p[i])*r[i]%p[i])return false;
         return true;
       };
       if(!check(y,D)){
         if(!_fmpq_reconstruct_fmpz(a,b,x,m)||!check(a,b)){ok=false;break;}
         fmpz_lcm(z,D,b);fmpz_divexact(y,z,D);fmpz_poly_scalar_mul_fmpz(v,v,y);
         fmpz_set(D,z);fmpz_divexact(y,D,b);fmpz_mul(y,y,a);
       }
       fmpz_poly_set_coeff_fmpz(v,j,y);
    }
    printf("%d %ld/%ld %s\n",k,fmpz_poly_max_bits(v),fmpz_bits(D),ok?"ok":"short");fflush(stdout);
    if(!probeOnly){
       if(!ok)return 2;
       fmpz_fprint(out,D);fputc(' ',out);fmpz_poly_fprint(out,v);fputc('\n',out);
    }
    fmpz_poly_clear(v);
 }
 if(out)assert(!fclose(out));printf("CPU %.2f\n",double(clock())/CLOCKS_PER_SEC);
}
