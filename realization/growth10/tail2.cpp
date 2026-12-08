// tail2.cpp  P D MODE    One level, codimension b = 2 (NOTES.md, Section 3).
// E: space of polynomials of degree <= D that vanish at 0 (the space W1 at the end of a block). Closure: add y if (t-c)y is in E for some c, y(0)=0
// and Jy is in E + (span of the y found before). Prints the histogram of the number x of independent y, and examples with the largest x.
// MODE A: W0(end) = 0, E = <z,(t-c1)z'> for every z, c1 in {0,1} (scaling of t). MODE M: E = <t^a,e> for every a, e.
// MODE B: W0(end) = <t^d>, E = <t^d,t^(d+1),e>; here x counts also t^d.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <map>
#include <string>
using namespace std; typedef array<int,14> V; int P,D; int inv_[64];
static bool zero(const V&v){for(int x:v)if(x)return false;return true;}
struct Sp{V r[12];int pv[12];int n=0; V red(V v)const{for(int i=0;i<n;i++){int f=v[pv[i]];if(f)for(int j=0;j<14;j++)v[j]=(v[j]+(P-f)*r[i][j])%P;}return v;}
 bool add(V v){v=red(v);for(int j=13;j>=0;j--)if(v[j]){int f=inv_[v[j]];for(int&x:v)x=x*f%P;r[n]=v;pv[n++]=j;return true;}return false;}};
static V J(const V&v){V w{};for(int i=0;i<13;i++)w[i+1]=v[i]*inv_[(i+1)%P]%P;return w;}
static V der(const V&v){V w{};for(int i=1;i<14;i++)w[i-1]=v[i]*(i%P)%P;return w;}
static V tmul(const V&v,int c){V w{};for(int i=0;i<13;i++)w[i+1]=v[i];for(int i=0;i<14;i++)w[i]=(w[i]+(P-c)*v[i])%P;return w;}
static int ev(const V&v,int c){int s=0;for(int i=13;i>=0;i--)s=(s*c+v[i])%P;return s;}
static bool divi(const V&v,int c,V&q){q=V{};int s=0;for(int i=13;i>=0;i--){s=(s*c+v[i])%P;if(i)q[i-1]=s;}return s==0&&q[0]==0;}
// closure: candidates y=e/(t-c), e in basis span vanishing at c
int closure(const vector<V>&E,const vector<V>&start,string*desc){Sp Y,W;for(auto&e:E)W.add(e);for(auto&y:start)Y.add(y);
 // candidates per node: a basis of {e in E : e(c)=0, (e/(t-c))(0)=0}
 static thread_local vector<vector<V>> cand;cand.assign(P,{});
 for(int c=0;c<P;c++){vector<V>b=E; // impose conditions
  for(int cond=0;cond<2;cond++){int k=-1;auto val=[&](const V&e){if(cond==0)return ev(e,c);V q;divi(e,c,q);return q[0];};
   if(cond==1&&c!=0)break; vector<int>vl;for(auto&e:b)vl.push_back(val(e));for(size_t i=0;i<b.size();i++)if(vl[i])k=i;if(k<0)continue;
   vector<V>nb;for(size_t i=0;i<b.size();i++)if((int)i!=k){int f=vl[i]*inv_[vl[k]]%P;V v=b[i];for(int j=0;j<14;j++)v[j]=(v[j]+(P-f)*b[k][j])%P;nb.push_back(v);}b=nb;}
  for(auto&e:b){V q;divi(e,c,q);cand[c].push_back(q);}}
 bool ch=true;while(ch){ch=false;for(int c=0;c<P;c++){auto&b=cand[c];if(b.empty())continue;
   // combos of b with J in W: linear algebra on residues
   vector<V>res,co;for(auto&y:b){res.push_back(W.red(J(y)));co.push_back(y);}
   vector<V>r2,c2;for(size_t i=0;i<b.size();i++){V r=res[i],y=co[i];for(size_t k=0;k<r2.size();k++){int p=13;while(!r2[k][p])p--;int f=r[p]*inv_[r2[k][p]]%P;if(f)for(int j=0;j<14;j++){r[j]=(r[j]+(P-f)*r2[k][j])%P;y[j]=(y[j]+(P-f)*c2[k][j])%P;}}
     if(zero(r)){V yy=y;if(W.add(yy)){Y.add(y);ch=true;if(desc){char s[200];string q;for(int j=1;j<=D;j++)q+=to_string(y[j])+" ";snprintf(s,200," node %d y=%s;",c,q.c_str());*desc+=s;}}}
     else{r2.push_back(r);c2.push_back(y);}}}}
 return Y.n;}
int main(int ac,char**av){P=atoi(av[1]);D=atoi(av[2]);char M=av[3][0];for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
 map<int,long>h;map<string,long>pat;map<int,int>shown;auto run=[&](const vector<V>&E,const vector<V>&st,const char*tag){int x=closure(E,st,0);h[x]++;if(x>=3){string d;closure(E,st,&d);string q;map<int,char>nm;nm[0]='0';for(size_t i=0;(i=d.find("node ",i))!=string::npos;i+=5){int c=atoi(d.c_str()+i+5);if(!nm.count(c))nm[c]="0abcdefgh"[nm.size()];q+=nm[c];}pat[q+" x="+to_string(x)]++;
  if(shown[x]++<1)printf("example x=%d %s:%s\n",x,tag,d.c_str());}};
 long N=1;for(int i=0;i<(M=='A'?D-1:D);i++)N*=P;
 if(M=='A')for(int c1=0;c1<2;c1++)for(long n=1;n<N;n++){V z{};long m=n;for(int i=2;i<=D;i++){z[i]=m%P;m/=P;}int p=D;while(!z[p])p--;if(z[p]!=1)continue;V u=tmul(der(z),c1);Sp s;s.add(z);if(!s.add(u))continue;if(c1&&zero(der(z)))continue;run({z,u},{},c1?"c1=1":"c1=0");}
 else for(int a=1;a<=D;a++)for(long n=1;n<N;n++){V e{};long m=n;for(int i=1;i<=D;i++){e[i]=m%P;m/=P;}int p=D;while(!e[p])p--;if(e[p]!=1||e[a])continue;V ta{},tb{};ta[a]=1;if(M=='M')run({ta,e},{},"mono");else{if(a+1>D||e[a+1])continue;tb[a+1]=1;run({ta,tb,e},{ta},"B");}}
 printf("P=%d D=%d mode %c: ",P,D,M);for(auto&x:h)printf(" x=%d:%ld",x.first,x.second);puts("");for(auto&x:pat)printf("   nodes in the order found (the first one is used last; equal letters = equal nodes != 0) %s: %ld\n",x.first.c_str(),x.second);}
