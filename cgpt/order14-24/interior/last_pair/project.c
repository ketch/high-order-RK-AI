/* Modular image of the full fixed-degree regular A1 scale projection. */
#include "../poly.c"
#include <stdint.h>
#include <stdio.h>
#include <flint/ulong_extras.h>
typedef uint32_t word;
static word prime, generator;
static word mul(word a, word b) {return (uint64_t)a*b%prime;}
static word power(word a, unsigned n) {
    word s=1;
    while(n) {if(n&1) s=mul(s,a); a=mul(a,a); n>>=1;}
    return s;
}
static void transform(word *v, int n, int inverse) {
    for(int i=1,j=0;i<n;i++) {
        int bit=n>>1;
        while(j&bit) {j^=bit;bit>>=1;}
        j^=bit;
        if(i<j){word tmp=v[i];v[i]=v[j];v[j]=tmp;}
    }
    for(int step=2;step<=n;step*=2) {
        word root=power(generator,(prime-1)/step);
        if(inverse) root=power(root,prime-2);
        for(int j=0;j<n;j+=step) {
            word u=1;
            for(int i=0;i<step/2;i++) {
                word x=v[i+j],y=mul(u,v[i+j+step/2]);
                v[i+j]=(x+y>=prime)?x+y-prime:x+y;
                v[i+j+step/2]=(x>=y)?x-y:x+prime-y;
                u=mul(u,root);
            }
        }
    }
    if(inverse){word den=power(n,prime-2);for(int i=0;i<n;i++) v[i]=mul(v[i],den);}
}
static word *read_grid(FILE *in,int nk,int nx) {
    char *line=NULL;size_t cap=0;
    if(getline(&line,&cap,in)<0) abort();
    line[strcspn(line,"\r\n")]=0;
    poly *v=parse(line);free(line);
    word *out=calloc((size_t)nx*nk,sizeof(word));
    if(!out || !fmpz_fdiv_ui(fmpq_denref(v->content),prime)) abort();
    word scalar=mul(fmpz_fdiv_ui(fmpq_numref(v->content),prime),
                    power(fmpz_fdiv_ui(fmpq_denref(v->content),prime),prime-2));
    fmpz_t z;fmpz_init(z);
    for(slong i=0;i<fmpq_mpoly_length(v,ctx);i++) {
        ulong e[2];fmpq_mpoly_get_term_exp_ui(e,v,i,ctx);
        if(e[0]>=nk || e[1]>=nx) abort();
        fmpz_mpoly_get_term_coeff_fmpz(z,v->zpoly,i,ctx->zctx);
        out[e[1]*nk+e[0]]=mul(scalar,fmpz_fdiv_ui(z,prime));
    }
    fmpz_clear(z);clearpoly(v);return out;
}
static void tensor(word *grid,int nk,int nx,int inverse) {
    word *column=malloc(nx*sizeof(word));
    for(int x=0;x<nx;x++) transform(grid+x*nk,nk,inverse);
    for(int k=0;k<nk;k++){
        for(int x=0;x<nx;x++) column[x]=grid[x*nk+k];
        transform(column,nx,inverse);
        for(int x=0;x<nx;x++) grid[x*nk+k]=column[x];
    }
    free(column);
}
static void specialize(nmod_poly_t v,const word *data,int stride,int index,int n) {
    nmod_poly_zero(v);
    for(int j=0;j<=n;j++) nmod_poly_set_coeff_ui(v,j,data[j*stride+index]);
}
static word project(nmod_poly_t c,nmod_poly_t d,int m,int n) {
    int i=nmod_poly_degree(c),j=nmod_poly_degree(d);
    if(i<0 || j<0 || (i<m && j<n)) return 0;
    word v=nmod_poly_resultant(c,d);
    if(i<m){
        v=mul(v,power(nmod_poly_get_coeff_ui(d,j),m-i));
        if(((m-i)*n)%2 && v) v=prime-v;
    }
    if(j<n) v=mul(v,power(nmod_poly_get_coeff_ui(c,i),n-j));
    return v;
}
/* The two derivatives of the padded resultant for D+u and D+ux.
   At an invertible residue in F_p[x]/C the logarithmic derivative is a trace.
   The fallback interpolates the degree-at-most-29 univariate determinant. */
static void derivatives(word *v0,word *v1,word h,nmod_poly_t c,nmod_poly_t d){
    nmod_poly_t q,b,cd,r;nmod_poly_init(q,prime);nmod_poly_init(b,prime);
    nmod_poly_init(cd,prime);nmod_poly_init(r,prime);
    int m=nmod_poly_degree(c);
    if (h && m==29) {
        nmod_poly_rem(r,d,c);
        if(!nmod_poly_invmod(b,r,c))abort();
        nmod_poly_derivative(cd,c);nmod_poly_mulmod(q,cd,b,c);
        word inv=power(nmod_poly_get_coeff_ui(c,m),prime-2);
        *v0=mul(h,mul(nmod_poly_get_coeff_ui(q,m-1),inv));
        nmod_poly_shift_left(r,q,1);nmod_poly_rem(q,r,c);
        *v1=mul(h,mul(nmod_poly_get_coeff_ui(q,m-1),inv));
    }else{
        for(int j=0;j<2;j++){
            word base=nmod_poly_get_coeff_ui(d,j),delta[30],der=0;
            for(int i=0;i<=29;i++){
                nmod_poly_set_coeff_ui(d,j,(base+i)%prime);
                delta[i]=project(c,d,29,480);
            }
            nmod_poly_set_coeff_ui(d,j,base);
            for(int i=1;i<=29;i++){
                for(int l=0;l<=29-i;l++)delta[l]=(prime+delta[l+1]-delta[l])%prime;
                word z=mul(delta[0],power(i,prime-2));
                der=(der+((i&1)?z:prime-z))%prime;
            }
            if(j)*v1=der;else *v0=der;
        }
    }
    nmod_poly_clear(q);nmod_poly_clear(b);nmod_poly_clear(cd);nmod_poly_clear(r);
}
static void emit(FILE *out,word *v,int length,int bound){
    transform(v,length,1);
    int degree=length-1;while(degree>=0&&!v[degree])degree--;
    if (degree>bound || degree<0)abort();
    for(int i=0;i<=degree;i++)fprintf(out,"%u%c",v[i],i==degree?'\n':' ');
}
int main(int argc,char **argv){
    if(argc!=4 && argc!=5) return 2;
    prime=strtoul(argv[2],NULL,10);
    if(prime>1073741824 || (prime-1)%65536 || !n_is_prime(prime)) return 2;
    generator=n_primitive_root_prime(prime);
    start(); FILE *in=fopen(argv[1],"r");if(!in)return 2;
    enum {K=1024,X=512,OUT=65536,M=29,N=480,BOUND=46820};
    word *curve=read_grid(in,OUT,M+1),*normal[7],*disc=calloc(K*X,sizeof(word));
    for(int i=0;i<7;i++){normal[i]=read_grid(in,K,X);tensor(normal[i],K,X,0);}
    fclose(in);
    nmod_poly_t s,c,d; nmod_poly_init(s,prime);nmod_poly_init(c,prime);nmod_poly_init(d,prime);
    for(int i=0;i<K*X;i++){
        nmod_poly_zero(s);
        for(int j=0;j<7;j++) nmod_poly_set_coeff_ui(s,j,normal[j][i]);
        int deg=nmod_poly_degree(s);
        if(deg==6) disc[i]=nmod_poly_discriminant(s);
        if(deg==5) disc[i]=mul(power(normal[5][i],2),nmod_poly_discriminant(s));
    }
    for(int j=0;j<7;j++) free(normal[j]);
    tensor(disc,K,X,1);
    word *large=calloc((size_t)(N+1)*OUT,sizeof(word));
    if(!large) abort();
    for(int j=0;j<X;j++)for(int i=0;i<K;i++){
        if(j>N || i>820){if(disc[j*K+i])abort();}
        else large[j*OUT+i]=disc[j*K+i];
    }
    if(argc==5){
        FILE *coeffs=fopen(argv[4],"w");if(!coeffs)abort();
        for(int j=0;j<=N;j++){
            for(int i=0;i<=820;i++)fprintf(coeffs,"%u%c",disc[j*K+i],i==820?'\n':' ');
        }
        fclose(coeffs);
    }
    free(disc);
    for(int j=0;j<=M;j++)transform(curve+j*OUT,OUT,0);
    for(int j=0;j<=N;j++)transform(large+j*OUT,OUT,0);
    word *result=calloc(OUT,sizeof(word)), *delta0=calloc(OUT,sizeof(word)), *delta1=calloc(OUT,sizeof(word));
    for(int i=0;i<OUT;i++){
        specialize(c,curve,OUT,i,M);specialize(d,large,OUT,i,N);
        result[i]=project(c,d,M,N);
        derivatives(delta0+i,delta1+i,result[i],c,d);
    }
    free(large);free(curve);
    transform(result,OUT,1);
    nmod_poly_zero(s);
    for(int i=0;i<OUT;i++){if(i>BOUND&&result[i])abort();nmod_poly_set_coeff_ui(s,i,result[i]);}
    if(nmod_poly_is_zero(s))abort();
    free(result);
    FILE *out=fopen(argv[3],"w");if(!out)return 2;
    int degree=nmod_poly_degree(s);
    for(int i=0;i<=degree;i++)fprintf(out,"%lu%c",nmod_poly_get_coeff_ui(s,i),i==degree?'\n':' ');
    emit(out,delta0,OUT,BOUND);emit(out,delta1,OUT,BOUND);
    free(delta0);free(delta1);fclose(out);
    printf("[M] prime %u, full projection degree %d, homogeneous bound %d\n",prime,degree,BOUND);
    nmod_poly_factor_t fac;nmod_poly_factor_init(fac);nmod_poly_factor_squarefree(fac,s);
    for(int i=0;i<fac->num;i++)printf("[M] multiplicity %ld layer degree %ld\n",fac->exp[i],nmod_poly_degree(fac->p+i));
    nmod_poly_factor_clear(fac);nmod_poly_clear(s);nmod_poly_clear(c);nmod_poly_clear(d);return 0;
}
