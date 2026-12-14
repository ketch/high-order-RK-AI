#include <iostream>
#include <vector>
#include <cstdint>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>

#include <string>
static std::vector<unsigned> payload;
#include "probe_sample.hpp"
using namespace std;
int main(int argc,char**argv){
 assert(argc==6||argc==7);
 FILE*fp=fopen(argv[1],"r");assert(fp);
 long a=atol(argv[2]),b=atol(argv[3]);int total=atoi(argv[4]);
 assert(b>0&&b<1001&&a>=-1000&&a<=1000&&total>0);
 FILE*out=fopen(argv[5],"wb");assert(out);
 p=argc==7?atoi(argv[6]):2000000000;int good=0;unsigned target=324*41;
 for(int tries=0;good<total;tries++){
   if(tries>=total+12){cerr<<"fibre rejected"<<endl;return 2;}
   prime=p=n_nextprime(p,1);assert(p<(1u<<31));m=1;for(int i=0;i<5;i++)m*=2-p*m;m=-m;one=to(1);
   nmod_init(&mod,p);nmod_poly_init(relation,p);nmod_poly_init(rev,p);
   rewind(fp);for(auto&z:raw)z.clear();init(fp);
   slope=0;degree=324;::count=571;payload.clear();
   try{fibre(nmod_div((a+p)%p,b,mod),"");assert(payload.size()==target);
     assert(fwrite(&p,4,1,out)==1&&fwrite(payload.data(),4,target,out)==target);good++;
   }catch(const std::domain_error& e){cerr<<"reject "<<p<<" "<<e.what()<<endl;}
   nmod_poly_clear(relation);nmod_poly_clear(rev);
 }
 fclose(fp);assert(!fclose(out));cerr<<good<<" primes CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
