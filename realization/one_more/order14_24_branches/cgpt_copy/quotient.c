#include <flint/nmod_mat.h>
#include <stdint.h>
/* Dense matrices are row major. */
static void readmat(nmod_mat_t m, const uint64_t *a){
    for(slong i=0;i<m->r;i++) for(slong j=0;j<m->c;j++) nmod_mat_entry(m,i,j)=a[i*m->c+j];
}
static void writemat(uint64_t *a,nmod_mat_t m){
    for(slong i=0;i<m->r;i++) for(slong j=0;j<m->c;j++) a[i*m->c+j]=nmod_mat_entry(m,i,j);
}
long rref(uint64_t *a,long r,long c,long p){
    nmod_mat_t m;
    nmod_mat_init(m,r,c,p);
    readmat(m,a);
    long n=nmod_mat_rref(m);
    writemat(a,m); nmod_mat_clear(m);return n;
}
long rowrank(uint64_t *a,long r,long c,long p){
    nmod_mat_t m;
    nmod_mat_init(m,r,c,p);readmat(m,a);
    long n=nmod_mat_rank(m); nmod_mat_clear(m);return n;
}
void mul(uint64_t *out,const uint64_t *a,const uint64_t *b,long r,long n,long c,long p){
    nmod_mat_t m,k,v;
    nmod_mat_init(m,r,n,p);nmod_mat_init(k,n,c,p);nmod_mat_init(v,r,c,p);
    readmat(m,a); readmat(k,b);nmod_mat_mul(v,m,k);writemat(out,v);
    nmod_mat_clear(m);nmod_mat_clear(k);nmod_mat_clear(v);
}
