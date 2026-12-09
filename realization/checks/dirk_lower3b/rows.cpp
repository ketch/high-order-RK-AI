// Lemma 6 of dirk/lower3: two a-stages and two b-stages, X = 0.  Abstract model of the rows, without functionals, modulo P.
// usage: rows P ORDER MAXROWS DROP [FRACTION SEED TIMELIMIT]    ORDER: a, b, c up to the last of the four special stages, for example aabcb; then c-stages only.
//   DROP 0: all conditions; 1: A need not be injective on V_(k+1); 2: without wDA = wAD+wA^2; 3: without "D is diagonal" for c-rows; 4: b-stages explicit (control: 7)
//   FRACTION < 1: only this part of the states is continued at the last special stage (random).
// V_k(s) = K^m, coordinates: entries at the stages of order >= k.  D = diag(c_i).  A is lower triangular.
//   a-stage: a new coordinate.  b-stage: row r = e_i+(coordinates at a-stages), rA = a_i e_i-part + anything before.
//   c-stage: row r = e_i+(coordinates at a- and b-stages), rA and rD in V_(k+1), rA in the span of the earlier rows (a_i = 0), rDA = rAD+rA^2.
//   A injective on V_(k+1); no common eigenrow of A and D in V_(k+1) (E).
// Symmetries used: D -> D+const, scaling of (A,D) together, scaling of coordinates.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <map>
#include <ctime>
using namespace std; typedef long long ll;
int P,MAXR,DROP; string ORD; double FR; int iv[32]; const int M=13; static inline int md(int x){x%=P; return x<0?x+P:x;}
struct St{ int m=0; char ty[M]; signed char c[M],a[M]; signed char r[M][M],A[M][M]; }; // r[i], A[i]: row of stage i (if in V_(k+1)) and its image
ll cnt[20],fin[20]; int best=0; St bst; unsigned long long rs; bool stopall=false; map<string,ll> hist;
double rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0);}
int rankOf(int (*x)[M],int n,int w){ static int b[M][M]; memcpy(b,x,sizeof(int)*n*M); int r=0; for(int c=0;c<w&&r<n;c++){int p=-1; for(int i=r;i<n;i++) if(b[i][c]){p=i;break;} if(p<0) continue; for(int j=0;j<w;j++) swap(b[p][j],b[r][j]); int q=iv[b[r][c]]; for(int i=r+1;i<n;i++) if(b[i][c]){int z=P-b[i][c]*q%P; for(int j=c;j<w;j++) b[i][j]=(b[i][j]+z*b[r][j])%P;} r++;} return r;}
bool inj(const St&s){ if(DROP==1) return true; static int x[M][M]; int n=0; for(int i=0;i<s.m;i++) if(s.ty[i]!='a'){ for(int j=0;j<s.m;j++) x[n][j]=s.A[i][j]; n++; } return rankOf(x,n,s.m)==n; }
bool eig(const St&s,int i){ // is row i a common eigenrow
  int u=-1; for(int j=0;j<s.m;j++) if(s.r[i][j]){ if(u<0) u=s.c[j]; else if(u!=s.c[j]) return false; } int q=-1; for(int j=0;j<s.m;j++) if(s.r[i][j]){q=j;break;} int l=md(s.A[i][q]*iv[s.r[i][q]]); for(int j=0;j<s.m;j++) if(md(s.A[i][j]-l*s.r[i][j])) return false; return true;}
// check from the definitions: for every c-row r: rA and rD in V_(k+1), rDA = rAD+rA^2, rA ends before r.  coordinates in V_(k+1): elimination from the last stage.
bool image(const St&s,const int*y,int*out){ int v[M]; for(int j=0;j<s.m;j++){v[j]=y[j]; out[j]=0;} for(int i=s.m-1;i>=0;i--) if(v[i]){ if(s.ty[i]=='a') return false; int q=v[i]; for(int j=0;j<s.m;j++){ v[j]=md(v[j]-q*s.r[i][j]); out[j]=md(out[j]+q*s.A[i][j]); } } return true; }
bool verify(const St&s){ for(int i=0;i<s.m;i++) if(s.ty[i]=='c'){ int rD[M],rA[M],x[M],y[M]; for(int j=0;j<s.m;j++){ rD[j]=md(s.r[i][j]*s.c[j]); rA[j]=s.A[i][j]; if(j>=i&&rA[j]) return false; } if(!image(s,rD,x)||!image(s,rA,y)) return false; for(int j=0;j<s.m;j++) if(md(x[j]-rA[j]*s.c[j]-y[j])) return false; } return true; }
ll bad=0;
void dump(const St&s){ for(int i=0;i<s.m;i++){ printf("     %c c=%d",s.ty[i],s.c[i]); if(s.ty[i]!='a'){ printf(" a=%d r=",s.a[i]); for(int j=0;j<s.m;j++) printf("%d ",s.r[i][j]); printf(" rA="); for(int j=0;j<s.m;j++) printf("%d ",s.A[i][j]); } printf("\n"); } }
void go(const St&s);
void addc(const St&s){ int m=s.m; int X[M],nx=0,B[M],nb=0; for(int j=0;j<m;j++){ if(s.ty[j]!='c') X[nx++]=j; if(s.ty[j]!='a') B[nb++]=j; }
  int nc=nx+nb+nb; // x, be (rA = sum be r_l), ga (rD-c r = sum ga r_l)
  for(int c=0;c<P;c++){ int e[40][40]; int ne=0; memset(e,0,sizeof e);
    if(DROP==3){ for(int i=0;i<nx;i++) e[ne++][i]=1; } else
    for(int j=0;j<m;j++){ for(int i=0;i<nx;i++) if(X[i]==j) e[ne][i]=md(s.c[j]-c); for(int l=0;l<nb;l++) e[ne][nx+nb+l]=md(-s.r[B[l]][j]); ne++; }
    // (c be_l r_l) + ga_l r_l A = be_l r_l D + be_l r_l A
    if(DROP!=2) for(int j=0;j<m;j++){ for(int l=0;l<nb;l++){ int b=B[l]; e[ne][nx+l]=md((c-s.c[j])*s.r[b][j]-s.A[b][j]); e[ne][nx+nb+l]=s.A[b][j]; } ne++; }
    int r=0,pc[40]; for(int q=0;q<nc&&r<ne;q++){int p=-1; for(int i=r;i<ne;i++) if(e[i][q]){p=i;break;} if(p<0) continue; if(p!=r) for(int j=0;j<nc;j++) swap(e[p][j],e[r][j]); int z=iv[e[r][q]]; for(int j=q;j<nc;j++) e[r][j]=e[r][j]*z%P; for(int i=0;i<ne;i++) if(i!=r&&e[i][q]){int w=P-e[i][q]; for(int j=q;j<nc;j++) e[i][j]=(e[i][j]+w*e[r][j])%P;} pc[r++]=q;}
    int d=nc-r; if(!d) continue; bool is[40]={0}; for(int i=0;i<r;i++) is[pc[i]]=true; int fr[40],nf=0; for(int q=0;q<nc;q++) if(!is[q]) fr[nf++]=q;
    ll tot=1; for(int i=0;i<d;i++) tot*=P;
    for(ll code=1;code<tot;code++){ int v[40]={0}; ll z=code; int f=0; for(int i=0;i<d;i++){ int co=z%P; z/=P; if(!f) f=co; v[fr[i]]=co; } if(f!=1) continue; for(int i=0;i<r;i++){int t=0; for(int g=0;g<nf;g++) t+=e[i][fr[g]]*v[fr[g]]; v[pc[i]]=md(-t);}
      St n=s; n.m=m+1; n.ty[m]='c'; n.c[m]=c; n.a[m]=0; for(int i=0;i<m;i++){n.r[i][m]=0; n.A[i][m]=0;} memset(n.r[m],0,sizeof n.r[m]); memset(n.A[m],0,sizeof n.A[m]); n.r[m][m]=1; for(int i=0;i<nx;i++) n.r[m][X[i]]=v[i]; for(int l=0;l<nb;l++) for(int j=0;j<m;j++) n.A[m][j]=(n.A[m][j]+v[nx+l]*s.r[B[l]][j])%P;
      if(!inj(n)||eig(n,m)) continue; go(n); if(stopall) return; } } }
double TL=1e9; ll tick=0;
void go(const St&s){ if(stopall) return; if(DROP!=2&&DROP!=3&&s.m>=best&&!verify(s)) bad++; if(!(++tick&4095)&&clock()>TL*CLOCKS_PER_SEC){ stopall=true; return; } cnt[s.m]++; int L=ORD.size(); if(s.m>=L&&s.m>best){best=s.m; bst=s;} if(s.m>=MAXR){ return; }
  char t= s.m<L?ORD[s.m]:'c'; int m=s.m; if(t=='c'){ addc(s); return; }
  if(t=='a'){ bool allz=true; for(int i=0;i<m;i++) if(s.c[i]||(s.ty[i]=='b'&&s.a[i])) allz=false; for(int c=0;c<P;c++){ if(m==0&&c) break; if(allz&&c>1) break; if(FR<1&&m+1==(int)ORD.size()&&rnd()>FR) continue; St n=s; n.m=m+1; n.ty[m]='a'; n.c[m]=c; n.a[m]=0; for(int i=0;i<m;i++){n.r[i][m]=0;n.A[i][m]=0;} go(n);} return; }
  // b-stage
  int X[M],nx=0; for(int j=0;j<m;j++) if(s.ty[j]=='a') X[nx++]=j; int nu=nx+m; ll tot=1; for(int i=0;i<nu;i++) tot*=P; bool firstb=true; for(int i=0;i<m;i++) if(s.ty[i]!='a') firstb=false;
  bool allz=true; for(int i=0;i<m;i++) if(s.c[i]||(s.ty[i]=='b'&&s.a[i])) allz=false;
  for(int a=0;a<(DROP==4?1:P);a++) for(int c=0;c<P;c++){ if(allz&&(c>1||(c==0&&a>1))) continue;
    for(ll code=0;code<tot;code++){ int v[2*M]; ll z=code; int f=0; for(int i=0;i<nu;i++){v[i]=z%P; z/=P; if(!f) f=v[i];} 
      if(firstb){ bool ok=true; for(int i=0;i<nx&&ok;i++){ int g=v[i]?v[i]:v[nx+X[i]]; if(g>1) ok=false; } if(!ok) continue; } else if(f>1) continue;
      if(FR<1&&m+1==(int)ORD.size()&&rnd()>FR) continue;
      St n=s; n.m=m+1; n.ty[m]='b'; n.c[m]=c; n.a[m]=a; for(int i=0;i<m;i++){n.r[i][m]=0;n.A[i][m]=0;} memset(n.r[m],0,sizeof n.r[m]); memset(n.A[m],0,sizeof n.A[m]); n.r[m][m]=1; for(int i=0;i<nx;i++) n.r[m][X[i]]=v[i]; for(int j=0;j<m;j++) n.A[m][j]=v[nx+j]; n.A[m][m]=a; 
      if(!inj(n)||eig(n,m)) continue; go(n); if(stopall) return; } } }
int main(int n_,char**v_){ P=atoi(v_[1]); ORD=v_[2]; MAXR=atoi(v_[3]); DROP=atoi(v_[4]); FR=n_>5?atof(v_[5]):1; rs=n_>6?atoll(v_[6])*7919+12345:1; for(int i=1;i<P;i++) for(int j=1;j<P;j++) if(i*j%P==1) iv[i]=j;
  if(n_>7) TL=atof(v_[7]); St s; memset(&s,0,sizeof s); go(s); if(stopall) printf("[cut by the time limit] "); printf("P=%d order %s then c..., DROP=%d, fraction %g: largest number of rows %d%s; states by number of rows:",P,ORD.c_str(),DROP,FR,best,best>=MAXR?" (= limit of the run)":""); for(int i=1;i<20;i++) if(cnt[i]) printf(" %d:%lld",i,cnt[i]); printf("\n"); if(bad) printf("  VERIFICATION FAILED %lld times\n",bad); dump(bst); }
