// Exact test of the lemma of Section 2 on tableaux that satisfy order conditions: take a 14-stage tableau of order 10 over F_P, replace b by
// b' = b + (row killing E_{p-1}); then (A,C,eta,b') satisfies all caterpillar conditions of order p (asserted on all words). Histogram of (dim Fh_1..Fh_5) over b' with h' != 0.
// If the rows b'w do not span, the quotient tableau is meant; the dimensions of the row spaces are the same.  Bound tested: dim Fh_5 >= 6.
// Run: ./modify_b FILE P p max_samples      (all b' if their number is <= max_samples, else random)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <map>
#include <random>
#include <cassert>
#include <cstring>
using namespace std; typedef vector<int> V; typedef vector<V> M; int P; vector<int> I_;
int md(long x){x%=P;return x<0?x+P:x;}
V rref(M&m){V piv;int r=0,n=m.empty()?0:m[0].size();for(int c=0;c<n&&r<(int)m.size();c++){int i=r;while(i<(int)m.size()&&!m[i][c])i++;if(i==(int)m.size())continue;swap(m[i],m[r]);long iv=I_[m[r][c]];for(int&x:m[r])x=x*iv%P;
  for(i=0;i<(int)m.size();i++)if(i!=r&&m[i][c]){long f=m[i][c];for(int k=c;k<n;k++)m[i][k]=md(m[i][k]-f*m[r][k]);}piv.push_back(c);r++;}m.resize(r);return piv;}
M null_(M m,int n){V p=rref(m);vector<char>is(n,0);for(int c:p)is[c]=1;M o;for(int f=0;f<n;f++)if(!is[f]){V v(n,0);v[f]=1;for(size_t i=0;i<p.size();i++)v[p[i]]=md(-m[i][f]);o.push_back(v);}return o;}
int n=14;M A;V c,eta,b; V colA(const V&x){V y(n);for(int i=0;i<n;i++){long s=0;for(int j=0;j<i;j++)s+=(long)A[i][j]*x[j];y[i]=md(s);}return y;} V rowA(const V&x){V y(n);for(int j=0;j<n;j++){long s=0;for(int i=j+1;i<n;i++)s+=(long)A[i][j]*x[i];y[j]=md(s);}return y;}
int main(int ac,char**av){P=atoi(av[2]);int p=atoi(av[3]);long mx=atol(av[4]);I_.assign(P,0);I_[1]=1;for(int i=2;i<P;i++)I_[i]=md(-(long)(P/i)*I_[P%i]);
 A.assign(n,V(n,0));c=eta=b=V(n,0);FILE*f=fopen(av[1],"r");assert(f);char l[999];while(fgets(l,999,f)){char k[9];int i,j,v;if(l[0]=='#')continue;if(sscanf(l,"%8s",k)!=1)continue;if(!strcmp(k,"a")){assert(sscanf(l,"%*s %d %d %d",&i,&j,&v)==3);A[i-1][j-1]=md(v);}else{assert(sscanf(l,"%*s %d %d",&i,&v)==2);(k[0]=='c'?c:k[0]=='e'?eta:b)[i-1]=md(v);}}
 M E={eta};for(int k=1;k<p;k++){M T=E;for(auto&x:E){T.push_back(colA(x));V y(n);for(int i=0;i<n;i++)y[i]=(long)c[i]*x[i]%P;T.push_back(y);}rref(T);E=T;} M N=null_(E,n);int fr=N.size();
 long tot=1;bool all=true;for(int i=0;i<fr;i++){tot*=P;if(tot>mx){all=false;break;}}if(!all)tot=mx; mt19937_64 g(1);map<string,long>H;long viol=0;
 // end column test: c_n=1
 assert(c[n-1]==1);
 for(long q=0;q<tot;q++){V B=b;long r=q;for(int i=0;i<fr;i++){long s=all?r%P:g()%P;r/=P;for(int j=0;j<n;j++)B[j]=md(B[j]+s*N[i][j]);}
  if(q%997==0){ // all words |w|<=p-1
   for(int L=0;L<p;L++)for(int w=0;w<(1<<L);w++){V x=eta;long co=1;for(int k=0;k<L;k++)if(w>>k&1){x=colA(x);co=co*I_[k+1]%P;}else for(int i=0;i<n;i++)x[i]=(long)x[i]*c[i]%P;long s=0;for(int i=0;i<n;i++)s+=(long)B[i]*x[i]%P;assert(md(s)==co*I_[L+1]%P);}}
  V h=rowA(B);bool hz=true;for(int i=0;i<n;i++){h[i]=md(h[i]-(long)B[i]*md(1-c[i]));hz&=!h[i];} if(hz){H["h=0"]++;continue;}
  const int K=5,D=K+1;M S;{V v(D,0);v[0]=1;v.insert(v.end(),B.begin(),B.end());S.push_back(v);}string key=B[n-1]?"end column, Fh_1..5 =":"b_n=0,     Fh_1..5 =";int last=0;
  for(int k=1;k<=K;k++){M T=S;for(auto&x:S){V y(x.begin()+D,x.end());V a=rowA(y);V u(D,0),w(D,0);for(int i=0;i+1<D;i++){u[i+1]=(long)x[i]*I_[i+1]%P;w[i+1]=x[i];}u.insert(u.end(),a.begin(),a.end());for(int i=0;i<n;i++)w.push_back((long)y[i]*md(1-c[i])%P);T.push_back(u);T.push_back(w);}V pv=rref(T);S=T;last=0;for(int z:pv)last+=z>=D;key+=" "+to_string(last);}
  H[key]++;viol+=last<6;}
 printf("%s p=%d: dim E_%d=%zu free=%d, %s %ld b'; violations of dim Fh_5>=6: %ld\n",av[1],p,p-1,E.size(),fr,all?"all":"random",tot,viol);for(auto&x:H)printf("   %8ld  %s\n",x.second,x.first.c_str());}
