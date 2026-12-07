// Test of the lemma of Section 2 (steps (i)-(iv)) on complete small systems over F_P, P >= 7.
// System: n stages, A strictly lower triangular, D diagonal with d_1 = 0, start vector z with z_1 = 1; model A -> int_0^t, D -> t, z -> 1.
// (This is the transposed, reversed tableau of the notes. No order conditions are imposed.)
// "consecutive-zeros": a_1 = a_2 = 0 or a_2 = a_3 = 0 for the moments a_k of u_3. Claims tested, for systems whose words span:
//   Step 1: consecutive zeros (a_i = a_{i+1} = 0) and dim F_4 = 4 imply (0,t^{i+1}) in S_3, which the order conditions exclude ("step1-ok");
//   Steps 2-4: otherwise the conclusion of "Opening" holds;   "Six stages": a row v != 0 on 2..7 killing F_5 occurs only with consecutive zeros.
// Everything (F_k, spanning, visibility) is computed from the words themselves. The relations derived in the notes are NOT used in mode "brute".
//   mode enum : all chains u_1,...,u_5 from my written-out relations (exhaustive for generic chains, up to rescaling of the stages, of t, and with del_2 = 1);
//               every 6-stage and 7-stage system is re-checked from the words.
//   mode brute: stages are added with random rows; a stage is accepted if some row on 2..j+2 kills the F_j computed from the words.
//   control = 1: D may have a subdiagonal entry at the newest stage for j = 4, 5 (then "d_5 = d_6 implies be_4 = 0" fails).
// Run: ./openings_end enum P control [part [1 = drop chains with consecutive zeros [workers index]]] | ./openings_end brute P samples seed
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <random>
#include <string>
#include <map>
#include <cassert>
using namespace std;
typedef vector<int> V; typedef vector<V> M;
int P; int inv_[2000]; inline int md(long x){x%=P; return x<0?x+P:x;}
// row-reduce in place, columns in natural order; returns pivot list
V rref(M&m){ V piv; int r=0,n=m.empty()?0:m[0].size();
  for(int c=0;c<n&&r<(int)m.size();c++){int i=r;while(i<(int)m.size()&&!m[i][c])i++; if(i==(int)m.size())continue; swap(m[i],m[r]);
    int iv=inv_[m[r][c]]; for(int&x:m[r])x=x*iv%P;
    for(i=0;i<(int)m.size();i++)if(i!=r&&m[i][c]){int f=m[i][c];for(int k=c;k<n;k++)m[i][k]=md(m[i][k]-(long)f*m[r][k]);} piv.push_back(c);r++;}
  m.resize(r); return piv;}
M null_(M m,int n){V p=rref(m);vector<char>is(n,0);for(int c:p)is[c]=1;M out;for(int f=0;f<n;f++)if(!is[f]){V v(n,0);v[f]=1;for(size_t i=0;i<p.size();i++)v[p[i]]=md(-m[i][f]);out.push_back(v);}return out;}
struct Sys{int n; int A[8][8],D[8][8],z[8]; Sys(){memset(this,0,sizeof*this);} };
const int DEG=6;                       // polynomials t^0..t^DEG in front, then the n entries
struct Info{int dimF[6]; bool span; bool hid[4]; M F[6];};
Info info(const Sys&s,int K){ Info R; int n=s.n; M S; V v(DEG+1+n,0); v[0]=1; for(int i=0;i<n;i++)v[DEG+1+i]=s.z[i]; S.push_back(v);
  for(int k=0;k<=K;k++){ if(k){M T=S; for(auto&r:S){V a(DEG+1+n,0),c(DEG+1+n,0); for(int i=0;i<DEG;i++){a[i+1]=r[i]*inv_[(i+1)%P]%P;c[i+1]=r[i];}
        for(int i=0;i<n;i++){long x=0,y=0;for(int j=0;j<=i;j++){x+=s.A[i][j]*r[DEG+1+j];y+=s.D[i][j]*r[DEG+1+j];}a[DEG+1+i]=md(x);c[DEG+1+i]=md(y);} T.push_back(a);T.push_back(c);} S=T;}
    V p=rref(S); R.F[k].clear(); for(size_t i=0;i<p.size();i++)if(p[i]>DEG)R.F[k].push_back(V(S[i].begin()+DEG+1,S[i].end())); R.dimF[k]=R.F[k].size();
    if(k==3){ M X; for(auto&r:S){V q(r.begin()+DEG+1,r.end());q.insert(q.end(),r.begin(),r.begin()+DEG+1);X.push_back(q);} V pp=rref(X); M Z; for(size_t i=0;i<pp.size();i++)if(pp[i]>=n)Z.push_back(V(X[i].begin()+n,X[i].end())); int rk=Z.size(); for(int e=0;e<4;e++){M Y=Z;V q(DEG+1,0);q[e]=1;Y.push_back(q);rref(Y);R.hid[e]=((int)Y.size()==rk);} } }
  // spanning
  M W; V w(s.z,s.z+n); W.push_back(w); int old=0; while((int)W.size()!=old){old=W.size();M T=W;for(auto&r:W){V a(n),c(n);for(int i=0;i<n;i++){long x=0,y=0;for(int j=0;j<=i;j++){x+=s.A[i][j]*r[j];y+=s.D[i][j]*r[j];}a[i]=md(x);c[i]=md(y);}T.push_back(a);T.push_back(c);}rref(T);W=T;}
  R.span=((int)W.size()==n); return R;}
// rows on stages 2..n killing F
M killers(const M&F,int n){ M m; for(auto&r:F){assert(r[0]==0); m.push_back(V(r.begin()+1,r.end()));} if(m.empty())m.push_back(V(n-1,0)); return null_(m,n-1);}
map<string,long> cnt; mt19937 thin(11); bool onlygen=false;
string key(bool b,const char*a,const char*c){return b?a:c;}
bool classify6(const Sys&s,const Info&I,const V&u3,const V&u4){ // u3,u4 indexed from stage 2 (entry 0)
  // moments a_k = u3 D^k z, k=1..3, m_k = u4 D^k z, k=1..4
  V x(s.z,s.z+s.n); int a[5],m[5]; for(int k=1;k<=4;k++){V y(s.n);for(int i=0;i<s.n;i++){long q=0;for(int j=0;j<=i;j++)q+=s.D[i][j]*x[j];y[i]=md(q);}x=y; long p=0,q=0;for(size_t i=0;i<u3.size();i++)p+=u3[i]*x[i+1];for(size_t i=0;i<u4.size();i++)q+=u4[i]*x[i+1];a[k]=md(p);m[k]=md(q);}
  bool consec=(a[1]==0&&a[2]==0)||(a[2]==0&&a[3]==0); int d5=s.D[4][4],d6=s.D[5][5];
  bool open=(d5==d6)&&d6&&m[1]; for(int k=1;k<4;k++)open&=(m[k+1]==m[k]*d6%P); for(int k=1;k<3;k++)open&=(a[k+1]*(k+2)%P==(long)a[k]*d6*(k+1)%P); open&=a[1]!=0;
  bool st=true; for(int i=1;i<=2;i++)if(a[i]==0&&a[i+1]==0)st&=I.hid[i+1];
  string q="n=6 "+(consec?string("consecutive-zeros ")+key(st,"step1-ok","STEP1-VIOLATED"):string("generic ")+key(open,"opening-conclusion-holds","OPENING-CONCLUSION-VIOLATED")); cnt[q]++; return consec; }
void chain(Sys s,int j,const V&w,const V&Mw,bool cons,int control){ // w=u_{j-1} on stages 2..j+1, Mw[k]=w D^k z
  if(j==4){ bool cz=(!Mw[1]&&!Mw[2])||(!Mw[2]&&!Mw[3]); cnt[cz?"n=5 chains, consecutive zeros (sampled)":"n=5 chains, generic (all)"]++; cons=cz; }
  if(j==3)cons=!Mw[1]&&!Mw[2];                    // nu_1(u_2) = nu_2(u_2) = 0 gives a_2 = a_3 = 0
  // chains with consecutive zeros are excluded by Step 1; only a random sample is followed (about 2 values of d, one point for each), as a positive control
  if(cons&&onlygen)return;
  int nw=j+1; // index (0-based) of the new stage j+2
  for(int d=0;d<P;d++){ bool g=control&&j>=4; int nu=j+3+(g?1:0); // unknowns u'_2..u'_{j+1} (j of them), zeta, alpha, beta, [gamma]
    // Dz on old stages
    V Dz(nw);for(int i=0;i<nw;i++){long q=0;for(int l=0;l<=i;l++)q+=s.D[i][l]*s.z[l];Dz[i]=md(q);}
    M eq; // u'(D-d) = beta w on stages 2..j+1
    for(int i=0;i<j;i++){V e(nu,0); for(int l=i;l<j;l++)e[l]=s.D[l+1][i+1]; e[i]=md(e[i]-d); e[j+2]=md(-w[i]); if(g&&i==j-1)e[j+3]=1; eq.push_back(e);}
    V m1(nu,0); for(int i=0;i<j;i++)m1[i]=Dz[i+1]; m1[j]=d; if(g)m1[j+3]=s.z[nw-1];
    V cur=m1; vector<V> mom(7); mom[1]=m1; for(int k=1;k<=5;k++){V nx(nu);for(int l=0;l<nu;l++)nx[l]=cur[l]*d%P; nx[j+2]=md(nx[j+2]+Mw[k]); mom[k+1]=nx; if(k<=j-1){V e=nx; e[j+1]=md(e[j+1]-(long)(k+1)*Mw[k]); eq.push_back(e);} cur=nx;}
    M L=null_(eq,nu); int D_=L.size(); if(!D_)continue; long tot=1;for(int i=0;i<D_;i++)tot*=P;
    bool sam=cons&&tot>P; int left=1; if(sam&&thin()%(P/2))continue;
    for(long c=1;c<tot;c++){ if(sam){if(!left--)break; c=1+thin()%(tot-1);} V co(D_);long q=c;for(int i=0;i<D_;i++){co[i]=q%P;q/=P;} int lead=0;while(!co[lead])lead++; if(!sam&&co[lead]!=1)continue; // projective
      V x(nu,0);for(int i=0;i<D_;i++)if(co[i])for(int l=0;l<nu;l++)x[l]=(x[l]+co[i]*L[i][l])%P;
      Sys t=s; t.n=nw+1; t.z[nw]=x[j]; t.D[nw][nw]=d; if(g)t.D[nw][nw-1]=x[j+3];
      for(int i=0;i<j;i++){long r=(long)x[j+1]*w[i];for(int l=i+1;l<j;l++)r-=x[l]*s.A[l+1][i+1];t.A[nw][i+1]=md(r);}
      // first column from u_j del = 0
      long r=0; for(int l=0;l<j;l++){long de=0;for(int i=0;i<=l+1;i++)de+=(long)(t.A[l+1][i]-t.D[l+1][i])*t.z[i]; r+=x[l]*(long)md(de);}
      long de=0; for(int i=1;i<nw;i++)de+=(long)(t.A[nw][i]-t.D[nw][i])*t.z[i]; de-=(long)d*t.z[nw]; t.A[nw][0]=md(-r-de);
      V u(x.begin(),x.begin()+j);u.push_back(1); V mu(7,0);for(int k=1;k<=5;k++){long y=0;for(int l=0;l<nu;l++)y+=mom[k][l]*x[l];mu[k]=md(y);}
      if(!info(t,0).span)continue;                     // a prefix of a spanning system spans
      if(j>=4){ Info I=info(t,j); // validate the chain relations against the words
        for(auto&f:I.F[j]){long y=0;for(size_t l=0;l<u.size();l++)y+=u[l]*f[l+1];assert(md(y)==0);}
        bool iso=true;for(int k=1;k<=j;k++)iso&=(I.dimF[k]==k); 
        assert(I.span);
        assert(iso);                                   // step (iii): dim F_k = k for k <= j
        if(j==4)cons=classify6(t,I,w,u); else cnt[string("n=7 row v != 0 killing F_5: ")+(cons?"consecutive-zeros":"GENERIC, SIX-STAGES-VIOLATED")]++; }
      if(j<5)chain(t,j+1,u,mu,cons,control); } } }
int main(int c,char**v){ string mode=v[1];P=atoi(v[2]);assert(P>=7);inv_[1]=1;for(int i=2;i<P;i++)inv_[i]=md(-(long)(P/i)*inv_[P%i]);
  if(mode=="enum"){int control=atoi(v[3]); int part=c>4?atoi(v[4]):1; onlygen=c>5&&atoi(v[5]); long cs_=0; int nw_=c>6?atoi(v[6]):1,iw_=c>7?atoi(v[7]):0; mt19937 sub(7); // keep one in `part` of the 3-stage starts
    for(int d2=0;d2<2;d2++)for(int z2=0;z2<2;z2++){Sys s;s.n=2;s.z[0]=1;s.z[1]=z2;s.D[1][1]=d2;s.A[1][0]=md(1+d2*z2);
      for(int d3=0;d3<P;d3++)for(int q=1;q<P*P*P;q++){int x[3]={q%P,q/P%P,q/P/P};int l=0;while(!x[l])l++;if(x[l]!=1)continue; if(part>1&&sub()%part)continue; if(nw_>1&&(cs_++)%nw_!=iw_)continue; // (u', z_3, a_32)
        Sys t=s;t.n=3;t.z[2]=x[1];t.D[2][2]=d3;t.A[2][1]=x[2];t.A[2][0]=md((long)d3*x[1]-x[2]*z2-x[0]);
        V u={x[0],1},mu(7,0);long p2=1,p3=1;for(int k=1;k<=5;k++){p2=p2*d2%P;p3=p3*d3%P;mu[k]=md(x[0]*p2*z2+p3*x[1]);} chain(t,2,u,mu,false,control);} } }
  else { long N=atol(v[3]);mt19937_64 g(atol(v[4]));auto R=[&]{return (int)(g()%P);};
    for(long it=0;it<N;it++){Sys s;s.n=1;s.z[0]=1;V u3,u4;bool cons=false; bool ok=true; // j = n-2 when n stages are present
      while(ok&&s.n<7){int j=s.n-1; long tries=(j<=1?1:j==2?50:j==3?3000:j==4?60000:60000); bool acc=false;
        for(long q=0;q<tries&&!acc;q++){Sys t=s;int nw=s.n;t.n++;t.z[nw]=R();t.D[nw][nw]=(R()%3)?s.D[R()%nw][0]*0+R():s.D[nw-1][nw-1];for(int i=0;i<nw;i++)t.A[nw][i]=R();
          Info I=info(t,j<3?3:j); if(!I.span)continue; if(j==0){ if(md(t.A[1][0]-(long)t.D[1][1]*t.z[1])==0)continue; s=t;acc=true;break;}
          M k=killers(I.F[j],t.n); if(k.empty())continue; 
          assert(I.dimF[j]==j&&k.size()==1&&k[0].back()!=0); // (iii) from the words
          s=t;acc=true; if(j==3)u3=k[0]; if(j==4){u4=k[0];cons=classify6(t,I,u3,u4);} if(j==5)cnt[string("n=7 row v != 0 killing F_5: ")+(cons?"consecutive-zeros":"GENERIC, SIX-STAGES-VIOLATED")]++; }
        if(!acc){cnt["no extension found from n="+to_string(s.n)+(s.n==6?(cons?" (consecutive-zeros)":" (generic)"):"")]++;ok=false;} } } }
  for(int i=1;i<c;i++)printf("%s ",v[i]);puts("");for(auto&k:cnt)printf("  %10ld  %s\n",k.second,k.first.c_str()); }
