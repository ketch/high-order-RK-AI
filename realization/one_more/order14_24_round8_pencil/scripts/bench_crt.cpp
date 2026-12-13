// Timing of the per-slot work in lift.cpp's row lift (ours): one fmpz_multi_CRT_ui (with the same comb setup as
// lift.cpp) and one _fmpq_reconstruct_fmpz, with n primes above 2^21 (the height.py sequence) and random residues.
// usage: bench_crt N SLOTS
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/ulong_extras.h>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <ctime>
int main(int argc,char**argv){
 int n=atoi(argv[1]),slots=atoi(argv[2]);
 std::vector<ulong> p;ulong a=1ul<<21;
 for(int i=0;i<n;i++){a=n_nextprime(a,1);p.push_back(a);}
 fmpz_comb_t comb;fmpz_comb_temp_t temp;fmpz_comb_init(comb,p.data(),n);fmpz_comb_temp_init(temp,comb);
 fmpz_t mod,x,u,v;fmpz_init(mod);fmpz_init(x);fmpz_init(u);fmpz_init(v);fmpz_one(mod);
 for(int i=0;i<n;i++)fmpz_mul_ui(mod,mod,p[i]);
 std::vector<ulong> r(n);srand(1);
 clock_t t0=clock();
 for(int s=0;s<slots;s++){for(int i=0;i<n;i++)r[i]=rand()%p[i];fmpz_multi_CRT_ui(x,r.data(),comb,temp,0);}
 double tc=double(clock()-t0)/CLOCKS_PER_SEC/slots;
 t0=clock();int ok=0;
 for(int s=0;s<slots;s++){for(int i=0;i<n;i++)r[i]=rand()%p[i];fmpz_multi_CRT_ui(x,r.data(),comb,temp,0);
    ok+=_fmpq_reconstruct_fmpz(u,v,x,mod);}
 double tr=double(clock()-t0)/CLOCKS_PER_SEC/slots-tc;
 printf("n %d modulus bits %ld: CRT %.3g s per slot, rational reconstruction %.3g s per slot (%d of %d found)\n",
        n,long(fmpz_bits(mod)),tc,tr,ok,slots);
}
