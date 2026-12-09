/* elim PRIME OUT < MATRIX : row echelon form of a sparse integer matrix M modulo PRIME (< 2^31) and a basis of its right kernel.
   MATRIX (binary): int64 nrows, ncols; for each row: int64 nnz, int32 col[nnz] (increasing), int64 val[nnz].
   OUT (binary): int64 rank, k = ncols-rank, nz; int32 rows[rank] (independent rows); int32 freecol[k];
                 nz triples uint32 (column, vector, value): the kernel vector number i has 1 at freecol[i] and 0 at the other free columns. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32;
static u64 P;
static u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
static void rd(void*b,size_t s,size_t n){ if(fread(b,s,n,stdin)!=n){fprintf(stderr,"short input\n");exit(2);} }
typedef struct {int n; int32_t*c; u32*v;} Row;
int main(int argc,char**argv){
  P=strtoull(argv[1],0,10); if(P>>31){fprintf(stderr,"prime too large\n");return 2;}
  int64_t m,n; rd(&m,8,1); rd(&n,8,1);
  Row*U=calloc(n,sizeof(Row)); char*piv=calloc(n,1); u64*d=calloc(n,8); int32_t*I=malloc(4*(n+1)),*c=malloc(4*n); int64_t*v=malloc(8*n); int64_t r=0;
  for(int64_t i=0;i<m;i++){
    int64_t k; rd(&k,8,1); rd(c,4,k); rd(v,8,k); int first=-1;
    for(int j=0;j<k;j++){int64_t t=v[j]%(int64_t)P; d[c[j]]=t<0?t+P:t;}
    for(int x=c[0];x<n;x++){ u64 y=d[x]%P; d[x]=y; if(!y) continue;            /* every d[x] < 2^62 */
      if(piv[x]){ u64 f=P-y; Row u=U[x]; d[x]=0;
        for(int j=0;j<u.n;j++){u64 t=d[u.c[j]]+f*u.v[j]; d[u.c[j]]= t>>62 ? t%P : t;} }   /* f*v < 2^62, so t < 2^63 */
      else if(first<0) first=x; }
    if(first<0) continue;
    int q=0; for(int x=first+1;x<n;x++) if(d[x]) q++;
    Row u; u.n=q; u.c=malloc(4*q+4); u.v=malloc(4*q+4); u64 iv=pw(d[first],P-2); d[first]=0; q=0;
    for(int x=first+1;x<n;x++) if(d[x]){u.c[q]=x;u.v[q++]=d[x]*iv%P;d[x]=0;}     /* monic row, leading 1 not stored */
    U[first]=u; piv[first]=1; I[r++]=i; }
  int64_t k=n-r,nz=0,q=k; int32_t*fr=malloc(4*(k+1)); u32**K=calloc(n,sizeof(u32*)); u64*a=malloc(8*(k+1)); { int64_t s=0; for(int x=0;x<n;x++) if(!piv[x]) fr[s++]=x; }
  for(int x=n-1;x>=0;x--){
    if(!piv[x]){ K[x]=calloc(k,4); K[x][--q]=1; nz++; continue; }
    memset(a,0,8*k); int cnt=0,any=0; Row u=U[x];
    for(int j=0;j<u.n;j++){ u32*s=K[u.c[j]]; if(!s) continue; any=1; u64 f=P-u.v[j]; for(int64_t t=0;t<k;t++) a[t]+=f*s[t]; if(++cnt==2){cnt=0; for(int64_t t=0;t<k;t++) a[t]%=P;} }
    if(!any) continue; int64_t w=0; for(int64_t t=0;t<k;t++){a[t]%=P; if(a[t]) w++;}
    if(!w) continue; nz+=w; K[x]=malloc(4*k); for(int64_t t=0;t<k;t++) K[x][t]=a[t]; }
  FILE*g=fopen(argv[2],"wb"); fwrite(&r,8,1,g);fwrite(&k,8,1,g);fwrite(&nz,8,1,g);fwrite(I,4,r,g);fwrite(fr,4,k,g);
  for(int x=0;x<n;x++) if(K[x]) for(int64_t t=0;t<k;t++) if(K[x][t]){u32 b[3]={x,t,K[x][t]}; fwrite(b,4,3,g);}
  fclose(g); return 0; }
