// local.cpp: exhaustive search modulo a prime P for the stages 16..20 (check of order18_35/NOTES.md, Sections 4 to 6).
// It uses only the statements of Sections 2 and 3, not the types (O), (A), (Ch), (V1).. or any step of Sections 4 to 6.
//
// Unknowns at one end: nodes c_0..c_4 (stages 16..20), couplings a_ji (j > i), columns B, u (entries at 16..20; they are 0 before), numbers b, rh
// (ka = 0 without loss of generality: replace B by B-ka u; then rh becomes rh-2ka).
//  (R3) CB = 2AB-bu-rh Au     (R4) 3A^2B = CAB+b Au+rh A^2u     Zu = 0, ZB = 0  (Z = A^2-CA+AC)
//  (b,rh) != (0,0)  (om != 0)
//  for EVERY order of the five stages that is compatible with the couplings (exchanges of uncoupled neighbors):
//  (L1) u != 0 at the first stage   (L2) the columns B,u,Cu,AB,Au have rank 1,2,3,4,4 on the first 1..5 stages (table (T))
//  (L3) some combination of the words 1, C, A applied to nu^, (C-c)u, AB, Au is 0 at all five stages, coefficient of nu^ not 0  (the column e)
//  h = the combination of B,u,Cu,AB,Au that is 0 at all five stages.
// The other end: the same for c' = 1-c, a' = transposed and reversed.
// Claim tested: in every configuration that satisfies both ends, h (or h') has the form X1, X2 or X3 for some order of the stages.
//  X1: b != 0, h ~ AB-mu Au, mu = -b/c, 3mu = rh.   X2: b = 0, h ~ AB.   X3: b = 0, h ~ (C-c)B.
// usage: ./local [noE] [noEx] [no20]      controls: without (L3); without exchanges; without dim T_8(20) = 1
//        ./local fast [...]               the same result, faster: the configurations of 16..19 at this end are glued with those of 20..17 at the other end
//        ./local fast samp=K              only a fraction 1/K of the configurations of 16..19 (pseudorandom), for larger P
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <ctime>
#ifndef P
#define P 7
#endif
typedef int I; typedef uint64_t U;
static I inv_[P];
static inline I md(I x){ x%=P; return x<0?x+P:x; }
static long samp=1;
static bool noE=0,noEx=0,no20=0;
static I b,rh,c[5],a[5][5],u[5],B[5],Au[5],AB[5];
static std::unordered_map<U,unsigned char> M;      // config -> bit0: left solution exists, bit1: left solution without X form, bits 2,3,4: X1,X2,X3 occur
static long leaves=0,sols=0;

static I rankAdd(I (*E)[5], I &rk, const I *v0){    // E: echelon rows with pivot 1
  I v[5]; memcpy(v,v0,sizeof v);
  for(I r=0;r<rk;r++){ I p=0; while(!E[r][p]) p++; if(v[p]){ I f=v[p]; for(I k=0;k<5;k++) v[k]=md(v[k]-f*E[r][k]); } }
  I p=0; while(p<5&&!v[p]) p++; if(p==5) return 0;
  I f=inv_[v[p]]; for(I k=0;k<5;k++) E[rk][k]=v[k]*f%P; rk++; return 1;
}
static void entry(I j, I*v){ v[0]=B[j]; v[1]=u[j]; v[2]=c[j]*u[j]%P; v[3]=AB[j]; v[4]=Au[j]; }

static bool econd(const I*s){                       // (L3) for the order s
  I s0=s[0], ka=md(B[s0]*inv_[u[s0]]);
  I w[12][5];
  for(I j=0;j<5;j++){ w[0][j]=md(B[j]-ka*u[j]); w[1][j]=md((c[j]-c[s0])*u[j]); w[2][j]=AB[j]; w[3][j]=Au[j]; }
  for(I k=0;k<4;k++) for(I j=0;j<5;j++){ w[4+k][j]=c[j]*w[k][j]%P; I t=0; for(I i=0;i<j;i++) t+=a[j][i]*w[k][i]; w[8+k][j]=t%P; }
  I E[5][5]; I rk=0; for(I k=1;k<12;k++) rankAdd(E,rk,w[k]);
  return !rankAdd(E,rk,w[0]);
}
static bool used[5]; static I ord[5]; static int xform; static bool bad;
static void kernelform(){                           // h for the order ord: kernel of the entries at ord[0..3]
  I E[5][5]; I rk=0,v[5]; for(I k=0;k<4;k++){ entry(ord[k],v); rankAdd(E,rk,v); }
  // reduce fully
  I pv[5]; for(I r=0;r<rk;r++){ I p=0; while(!E[r][p]) p++; pv[r]=p; }
  for(I r=0;r<rk;r++) for(I q=0;q<rk;q++) if(q!=r&&E[q][pv[r]]){ I f=E[q][pv[r]]; for(I k=0;k<5;k++) E[q][k]=md(E[q][k]-f*E[r][k]); }
  I fr=0; for(fr=0;fr<5;fr++){ bool is=0; for(I r=0;r<rk;r++) is|=pv[r]==fr; if(!is) break; }
  I h[5]={0,0,0,0,0}; h[fr]=1; for(I r=0;r<rk;r++) h[pv[r]]=md(-E[r][fr]);
  if(h[1]||h[2]||!h[3]) return;
  I f=inv_[h[3]]; I h0=h[0]*f%P,h4=h[4]*f%P;
  if(b){ if(!h0&&rh&&md(3*h4+rh)==0) xform|=4; }
  else { if(!h0&&!h4) xform|=8; if(md(2*h4+rh)==0) xform|=16; }
}
// all orders of the stages 0..n-1 compatible with the couplings; checks L1, L2 (prefix of length n), for n = 5 also L3 and the form of h
static void orders(I k, I n, I E0[5][5], I rk0){
  if(bad) return;
  if(k==n){ if(n==5){ if(!noE&&!econd(ord)){ bad=1; return; } kernelform(); } return; }
  for(I j=0;j<n;j++) if(!used[j]){
    if(noEx&&j!=k) continue;
    bool ok=1; for(I i=0;i<j;i++) if(!used[i]&&a[j][i]) ok=0; if(!ok) continue;
    if(k==0&&!u[j]){ bad=1; return; }
    I E[5][5]; memcpy(E,E0,sizeof E); I rk=rk0,v[5]; entry(j,v); I d=rankAdd(E,rk,v);
    if(k<4&&!d){ bad=1; return; } if(k==4&&d&&!no20){ bad=1; return; }
    used[j]=1; ord[k]=j; orders(k+1,n,E,rk); used[j]=0; if(bad) return;
  }
}
static bool check(I n){ bad=0; xform=0; memset(used,0,sizeof used); I E[5][5]; memset(E,0,sizeof E); orders(0,n,E,0); return !bad; }

static U key(const I*cc, I aa[5][5]){               // canonical form under diagonal scaling: spanning forest of the couplings gets entries 1
  I d[5]={0,0,0,0,0}; 
  for(I r=0;r<5;r++) if(!d[r]){ d[r]=1; bool ch=1; while(ch){ ch=0; for(I j=0;j<5;j++) for(I i=0;i<j;i++) if(aa[j][i]){
      if(d[i]&&!d[j]){ d[j]=d[i]*inv_[aa[j][i]]%P; ch=1; } else if(d[j]&&!d[i]){ d[i]=aa[j][i]*d[j]%P; ch=1; } } } }
  U k=0; for(I j=0;j<5;j++) k=k*P+cc[j]; for(I j=0;j<5;j++) for(I i=0;i<j;i++) k=k*P+(U)(d[j]*aa[j][i]%P*inv_[d[i]]%P); return k;
}
static void unkey(U k,I*cc,I aa[5][5]){ memset(aa,0,25*sizeof(I)); for(I j=4;j>=0;j--) for(I i=j-1;i>=0;i--){ aa[j][i]=k%P; k/=P; } for(I j=4;j>=0;j--){ cc[j]=k%P; k/=P; } }

static void dfs(I j){
  if(j==5){ leaves++; if(!check(5)) return; sols++; unsigned char f=1; if(!xform) f|=2; f|=xform; M[key(c,a)]|=f; return; }
  I lim=1; for(I i=0;i<j;i++) lim*=P;
  for(c[j]=0;c[j]<P;c[j]++) for(I z=0;z<lim;z++){
    I t=z; for(I i=0;i<j;i++){ a[j][i]=t%P; t/=P; }
    I p=0,r=0,A2u=0,A2B=0,ACu=0,ACB=0; for(I i=0;i<j;i++){ I x=a[j][i]; p+=x*u[i]; r+=x*B[i]; A2u+=x*Au[i]; A2B+=x*AB[i]; ACu+=x*(c[i]*u[i]%P); ACB+=x*(c[i]*B[i]%P); }
    p%=P; r%=P;
    if(md(A2u-c[j]*p+ACu)||md(A2B-c[j]*r+ACB)||md(3*(A2B%P)-c[j]*r-b*p-rh*(A2u%P))) continue;
    Au[j]=p; AB[j]=r;
    I fa=0; for(I i=0;i<j;i++) if(a[j][i]){ fa=a[j][i]; break; }
    for(u[j]=0;u[j]<2;u[j]++) for(B[j]=0;B[j]<P;B[j]++){       // scaling of stage j: u_j = 1, or u_j = 0 and B_j = 1, or u_j = B_j = 0 and the first coupling = 1
      if(!u[j]){ if(B[j]>1) break; if(!B[j]&&fa>1) continue; }
      if(md(c[j]*B[j]-2*r+b*u[j]+rh*p)) continue;
      if(j<4&&!check(j+1)) continue;
      dfs(j+1);
    }
  }
}
static void report(long nc,long both,long viol,long x1,long x23,std::vector<U>&ex){
  if(nc) printf("  configurations (nodes, couplings) at one end: %ld\n",nc);
  printf("  configurations that satisfy both ends: %ld (h of the form X1 in %ld, X2 or X3 in %ld)\n  without any of the forms X1, X2, X3 at both ends: %ld\n",both,x1,x23,viol);
  for(U k:ex){ I cc[5],aa[5][5]; unkey(k,cc,aa); printf("   example: nodes"); for(I j=0;j<5;j++) printf(" %d",cc[j]); printf("  couplings"); for(I j=0;j<5;j++) for(I i=0;i<j;i++) if(aa[j][i]) printf(" a(%d,%d)=%d",16+j,16+i,aa[j][i]); printf("\n"); }
  printf("  %.1f s\n",clock()/(double)CLOCKS_PER_SEC);
}
static void reflect(const I*cc,I aa[5][5],I*c2,I a2[5][5]){ memset(a2,0,25*sizeof(I)); for(I i=0;i<5;i++) c2[i]=md(1-cc[4-i]); for(I j=0;j<5;j++) for(I i=0;i<j;i++) a2[j][i]=aa[4-i][4-j]; }

// ---- fast version ----
struct Sol{ signed char b,rh,u[4],B[4]; };
static std::unordered_map<U,std::vector<Sol>> M4;
static void scal4(I aa[5][5],I*d){ for(I i=0;i<5;i++) d[i]=0; for(I r=0;r<4;r++) if(!d[r]){ d[r]=1; bool ch=1; while(ch){ ch=0; for(I j=0;j<4;j++) for(I i=0;i<j;i++) if(aa[j][i]){
      if(d[i]&&!d[j]){ d[j]=d[i]*inv_[aa[j][i]]%P; ch=1; } else if(d[j]&&!d[i]){ d[i]=aa[j][i]*d[j]%P; ch=1; } } } } }
static U key4(const I*cc,I aa[5][5],const I*d){ U k=0; for(I j=0;j<4;j++) k=k*P+cc[j]; for(I j=0;j<4;j++) for(I i=0;i<j;i++) k=k*P+(U)(d[j]*aa[j][i]%P*inv_[d[i]]%P); return k; }
static void dfs4(I j){          // as dfs, up to stage 19
  if(j==4){ I d[5]; scal4(a,d); Sol s; s.b=b; s.rh=rh; for(I i=0;i<4;i++){ s.u[i]=d[i]*u[i]%P; s.B[i]=d[i]*B[i]%P; } M4[key4(c,a,d)].push_back(s); leaves++; return; }
  I lim=1; for(I i=0;i<j;i++) lim*=P;
  for(c[j]=0;c[j]<P;c[j]++) for(I z=0;z<lim;z++){
    I t=z; for(I i=0;i<j;i++){ a[j][i]=t%P; t/=P; }
    I p=0,r=0,A2u=0,A2B=0,ACu=0,ACB=0; for(I i=0;i<j;i++){ I x=a[j][i]; p+=x*u[i]; r+=x*B[i]; A2u+=x*Au[i]; A2B+=x*AB[i]; ACu+=x*(c[i]*u[i]%P); ACB+=x*(c[i]*B[i]%P); }
    p%=P; r%=P; if(md(A2u-c[j]*p+ACu)||md(A2B-c[j]*r+ACB)||md(3*(A2B%P)-c[j]*r-b*p-rh*(A2u%P))) continue;
    Au[j]=p; AB[j]=r; I fa=0; for(I i=0;i<j;i++) if(a[j][i]){ fa=a[j][i]; break; }
    for(u[j]=0;u[j]<2;u[j]++) for(B[j]=0;B[j]<P;B[j]++){
      if(!u[j]){ if(B[j]>1) break; if(!B[j]&&fa>1) continue; }
      if(md(c[j]*B[j]-2*r+b*u[j]+rh*p)) continue;
      if(check(j+1)) dfs4(j+1); } } }
static unsigned flags(const I*cc,I aa[5][5],const std::vector<Sol>&S,const I*d){     // all solutions at one end for a complete configuration
  unsigned F=0; memcpy(c,cc,sizeof c); memset(a,0,sizeof a);
  for(I j=0;j<5;j++) for(I i=0;i<j;i++) a[j][i]=(j<4?d[j]:1)*aa[j][i]%P*inv_[d[i]]%P;
  for(const Sol&s:S){ b=s.b; rh=s.rh; for(I i=0;i<4;i++){ u[i]=s.u[i]; B[i]=s.B[i]; }
    for(I j=0;j<5;j++){ I p=0,r=0; for(I i=0;i<j;i++){ p+=a[j][i]*u[i]; r+=a[j][i]*B[i]; } Au[j]=p%P; AB[j]=r%P; }
    I A2u=0,A2B=0,ACu=0,ACB=0; for(I i=0;i<4;i++){ I x=a[4][i]; A2u+=x*Au[i]; A2B+=x*AB[i]; ACu+=x*(c[i]*u[i]%P); ACB+=x*(c[i]*B[i]%P); }
    if(md(A2u-c[4]*Au[4]+ACu)||md(A2B-c[4]*AB[4]+ACB)||md(3*(A2B%P)-c[4]*AB[4]-b*Au[4]-rh*(A2u%P))) continue;
    for(u[4]=0;u[4]<P;u[4]++) for(B[4]=0;B[4]<P;B[4]++){ if(md(c[4]*B[4]-2*AB[4]+b*u[4]+rh*Au[4])) continue; if(check(5)){ F|=1|xform; if(!xform) F|=2; } } }
  return F; }
static void fast(){
  for(b=0;b<2;b++) for(rh=0;rh<P;rh++){ if(!b&&rh!=1) continue; memset(a,0,sizeof a); dfs4(0); }
  printf("P = %d%s%s%s (fast): stages 16..19 at one end: %ld solutions, %zu configurations, %.1f s\n",P,noE?" noE":"",noEx?" noEx":"",no20?" no20":"",leaves,M4.size(),clock()/(double)CLOCKS_PER_SEC); fflush(stdout);
  long both=0,viol=0,x1=0,x23=0,glued=0; std::vector<U> ex; I one[5]={1,1,1,1,1};
  for(auto&kv:M4){ if(samp>1&&(kv.first*0x9E3779B97F4A7C15ull>>20)%samp) continue; I cc[5],aa[5][5],c2[5],a2[5][5],d[5]; U k=kv.first; memset(aa,0,sizeof aa);
    for(I j=3;j>=0;j--) for(I i=j-1;i>=0;i--){ aa[j][i]=k%P; k/=P; } for(I j=3;j>=0;j--){ cc[j]=k%P; k/=P; }
    for(cc[4]=0;cc[4]<P;cc[4]++) for(I z=0;z<P*P*P;z++){ aa[4][1]=z%P; aa[4][2]=z/P%P; aa[4][3]=z/P/P; I fa=aa[4][1]?aa[4][1]:aa[4][2]?aa[4][2]:aa[4][3]; if(fa>1) continue;
      aa[4][0]=0; reflect(cc,aa,c2,a2); scal4(a2,d); auto it=M4.find(key4(c2,a2,d)); if(it==M4.end()) continue;
      for(I x=0;x<(fa?P:2);x++){ aa[4][0]=x; glued++; unsigned f=flags(cc,aa,kv.second,one); if(!f) continue; reflect(cc,aa,c2,a2); unsigned g=flags(c2,a2,it->second,d); if(!g) continue;
        // distinct (aa[4][.]) may be equivalent under scaling if the stages 16..19 are not connected; count classes by the canonical key
        U kk=key(cc,aa); auto&m=M[kk]; if(m) continue; m=1; both++; if((f&2)&&(g&2)){ viol++; if(ex.size()<4) ex.push_back(kk); } if(f&4) x1++; if(f&24) x23++; } } }
  if(samp>1) printf("  SAMPLE: one of %ld configurations of 16..19\n",samp); printf("  glued configurations tested: %ld\n",glued); report(0,both,viol,x1,x23,ex);
}
int main(int n,char**v){
  bool fa=0; for(I i=1;i<n;i++){ if(!strcmp(v[i],"noE")) noE=1; if(!strcmp(v[i],"noEx")) noEx=1; if(!strcmp(v[i],"no20")) no20=1; if(!strcmp(v[i],"fast")) fa=1; if(!strncmp(v[i],"samp=",5)) samp=atol(v[i]+5); }
  for(I x=1;x<P;x++) for(I y=1;y<P;y++) if(x*y%P==1) inv_[x]=y;
  if(fa){ fast(); return 0; }
  for(b=0;b<2;b++) for(rh=0;rh<P;rh++){ if(!b&&rh!=1) continue; dfs(0); }     // b = 0: scale rh = 1; b != 0: scale b = 1
  printf("P = %d%s%s%s: leaves %ld, solutions at one end %ld\n",P,noE?" noE":"",noEx?" noEx":"",no20?" no20":"",leaves,sols);
  long both=0,viol=0,x1=0,x23=0; std::vector<U> ex;
  for(auto&kv:M){ I cc[5],aa[5][5],c2[5],a2[5][5]; unkey(kv.first,cc,aa); reflect(cc,aa,c2,a2); auto it=M.find(key(c2,a2)); if(it==M.end()) continue; both++;
    if((kv.second&2)&&(it->second&2)){ viol++; if(ex.size()<4) ex.push_back(kv.first); } if(kv.second&4) x1++; if(kv.second&24) x23++; }
  report(M.size(),both,viol,x1,x23,ex);
}
