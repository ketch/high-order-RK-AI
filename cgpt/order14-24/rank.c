#include <stdio.h>
#include <flint/nmod_mat.h>

/* Rows are sparse on input. Refuse allocations larger than 240 MB. */
int main(void) {
    long nr,nc,p;
    if (scanf("%ld %ld %ld",&nr,&nc,&p)!=3 || nr<=0 || nc<=0 ||
        nr*nc>30000000L) return 1;
    nmod_mat_t m;
    nmod_mat_init(m,nr,nc,p);
    for (long i=0;i<nr;i++) {
        long size;
        if (scanf("%ld",&size)!=1) return 2;
        for (long k=0;k<size;k++) {
            long j,a;
            if (scanf("%ld %ld",&j,&a)!=2 || j<0 || j>=nc || a<0 || a>=p) return 3;
            nmod_mat_entry(m,i,j)=a;
        }
    }
    flint_set_num_threads(1);
    printf("%ld\n",nmod_mat_rank(m));
    nmod_mat_clear(m);
    return 0;
}
