// (16,25) modulo a prime q >= 19: random halves with 12 (left) and 13 (right, reflected, with the middle stage) stages, matched by hash.
// match16 q SEED NL NR MODE(gen|t7) OUT [SEED for the right halves].  A state is a list of functionals (order j, values on t..t^j); U(j) = common kernel in t P_{j-1} of those of order >= j.
#include <bits/stdc++.h>
using namespace std; typedef int I; typedef vector<I> V; typedef vector<V> M; typedef unsigned long long u64;
static I q; static V inv_; mt19937_64 rng; I rd(){return rng()%q;} I md(long a){a%=q; return a<0?a+q:a;}
struct F{int j; V v;}; struct St{vector<F> f; V x,k;};
static I rref(M&A,int n){int r=0;for(int c=0;c<n&&r<(int)A.size();c++){int p=r;while(p<(int)A.size()&&!A[p][c])p++;if(p==(int)A.size())continue;swap(A[p],A[r]);I t=inv_[A[r][c]];for(int i=c;i<n;i++)A[r][i]=A[r][i]*t%q;for(int i=0;i<(int)A.size();i++)if(i!=r&&A[i][c]){I s=q-A[i][c];for(int l=c;l<n;l++)A[i][l]=(A[i][l]+s*A[r][l])%q;}r++;}A.resize(r);return r;}
static M ker(M A,int n){int r=rref(A,n);V piv(n,-1);for(int i=0;i<r;i++){int c=0;while(!A[i][c])c++;piv[c]=i;}M K;for(int c=0;c<n;c++)if(piv[c]<0){V v(n,0);v[c]=1;for(int d=0;d<n;d++)if(piv[d]>=0)v[d]=md(-A[piv[d]][c]);K.push_back(v);}return K;}
static M rows(const St&s,int ord,int n){M A;for(auto&f:s.f)if(f.j>=ord)A.push_back(V(f.v.begin(),f.v.begin()+n));return A;}
static M U(const St&s,int j){return ker(rows(s,j,j),j);}
// all extensions by a stage of order j, diagonal k, node x: returns number of new dimensions of functionals, one random choice in nu
static int addst(const St&s,int j,I k,I x,const M&Uj1,V&nu){M S;for(auto&u:Uj1){V a(j,0),b(j,0);for(int i=0;i<j-1;i++){a[i+1]=u[i]*inv_[i+2]%q;b[i+1]=u[i];}for(int i=0;i<j-1;i++){a[i]=md(a[i]-(long)k*u[i]);b[i]=md(b[i]-(long)x*u[i]);}S.push_back(a);S.push_back(b);}
 M An=ker(S,j);M E=rows(s,j,j);int r0=rref(E,j);int d=(int)An.size()-r0;if(d<=0)return 0;for(int t=0;t<50;t++){V v(j,0);for(auto&a:An){I c=rd();for(int i=0;i<j;i++)v[i]=(v[i]+c*a[i])%q;}M G=E;G.push_back(v);if(rref(G,j)>r0){nu=v;return d;}}return 0;}
static bool dims(const St&s,initializer_list<pair<int,int>> l){for(auto p:l)if((int)U(s,p.first).size()!=p.second)return false;return true;}
static vector<St> step(const vector<St>&in,int j,bool expl_,bool scan,initializer_list<pair<int,int>> l,bool allk=false){vector<St> o;for(auto&s:in){M Uj=U(s,j-1);I k0=expl_?0:1+rd()%(q-1);for(I k=allk?0:k0;k<(allk?q:k0+1);k++){int n=scan?q:1;for(int a=0;a<n;a++){I x=scan?a:rd();V nu;if(!addst(s,j,k,x,Uj,nu))continue;bool same=false;for(size_t i=4;i<s.x.size();i++)if(s.x[i]==x)same=true;if(same||x==0)continue;St t=s;t.f.push_back({j,nu});t.x.push_back(x);t.k.push_back(k);if(dims(t,l))o.push_back(t);}}}return o;}
static vector<St> start(){St s;I xi=1+rd()%(q-1),th=rd();V m(5);I a=1,f=1;m[0]=1;for(int j=1;j<5;j++){I d=md(j+1-th);if(!d)return{};a=a*xi%q*inv_[d]%q;f=f*(j+1)%q;m[j]=a*f%q;}
 V n4(4);for(int i=0;i<4;i++)n4[i]=m[i+1]*inv_[i+2]%q;s.f={{4,n4},{5,m}};s.x={0,0,0,0,xi};s.k={0,0,0,0,0};s.x[1]=th;if(!dims(s,{{4,2},{5,4}}))return{};return{s};}   // x[1] stores theta
static vector<St> gen10(){auto v=start();v=step(v,5,false,true,{{4,1},{5,3}});v=step(v,6,true,false,{{4,0},{5,2},{6,5}});v=step(v,6,false,false,{{5,1},{6,4}});v=step(v,7,true,true,{{5,0},{6,3},{7,6}});v=step(v,7,false,true,{{6,2},{7,5}});return v;}
static I pw(I x,int i){I r=1;while(i--)r=r*x%q;return r;} static V ev(I x,int n){V v(n);for(int i=0;i<n;i++)v[i]=pw(x,i+1);return v;}
static V mJ(const V&f){V g(f.size()+1,0);for(size_t i=0;i<f.size();i++)g[i+1]=f[i]*inv_[i+2]%q;return g;} static V mT(const V&f){V g(f.size()+1,0);for(size_t i=0;i<f.size();i++)g[i+1]=f[i];return g;}
static V pad(V f,int n){f.resize(n,0);return f;} static I dot(const V&a,const V&b){long s=0;for(size_t i=0;i<min(a.size(),b.size());i++)s+=a[i]*b[i];return s%q;}
static vector<St> t7(){vector<St> o;I x=1+rd()%(q-1);V c={rd(),rd(),rd(),1};V v(6,0);for(int i=0;i<4;i++){v[i+2]=(v[i+2]+c[i])%q;v[i+1]=md(v[i+1]-(long)x*c[i]);} // v = t^2 (t-x) c
 V u(5);for(int i=0;i<5;i++)u[i]=(i+2)*v[i+1]%q; M K={pad(u,7),pad(mT(u),7),pad(v,7),pad(mT(mT(u)),7),pad(mT(v),7)};M B=ker(K,7);if(B.size()!=2)return o;V Jv=mJ(v);I e=dot(ev(x,7),Jv);
 for(int a=0;a<q;a++)for(int b=0;b<q;b++){V be(7);for(int i=0;i<7;i++)be[i]=(a*B[0][i]+b*B[1][i])%q;if(dot(be,Jv)!=e)continue;V al(be.begin(),be.begin()+6),a1(be.begin()+1,be.end());M U6=ker({al,a1},6);if(U6.size()!=4)continue;V r=ev(x,7);for(int i=0;i<7;i++)r[i]=md(r[i]-be[i]);
  bool ok=true;for(auto&f:U6)if(dot(r,mJ(f)))ok=false;if(!ok)continue;M W=ker({al,a1,ev(x,6)},6);if(W.size()!=3)continue;
  for(int y=1;y<q;y++)if(y!=x){M A;for(auto&f:W)A.push_back({dot(ev(y,6),f),dot(be,mJ(f)),dot(ev(y,7),mJ(f))});M C=A;if(rref(C,3)!=2||!C[0][0]||!C[1][1])continue;I k=C[0][2],t=C[1][2];
   V r10=ev(y,7);for(int i=0;i<7;i++)r10[i]=md(r10[i]-(long)t*be[i]);St s;s.f={{6,al},{6,a1},{7,r},{7,r10}};s.x={0,0,0,0,x,y};s.k={0,0,0,0,0,k};s.f.reserve(8);if(dims(s,{{6,2},{7,5}}))o.push_back(s);}}
 return o;}
static u64 hsh(const M&A){u64 h=1469598103934665603ULL;for(auto&r:A)for(I a:r){h^=a+1;h*=1099511628211ULL;h^=h>>29;}return h;}
static V refl; static M G; // B(t^a, t^b), a,b=1..9
static M perp(const M&A,int n,int m){M C;for(auto&a:A){V r(m,0);for(int b=0;b<m;b++){long s=0;for(int i=0;i<n;i++)s+=a[i]*G[i+1][b+1];r[b]=s%q;}C.push_back(r);}return ker(C,m);}
static string pr(const St&s){string o="x";for(I a:s.x)o+=" "+to_string(a);o+=" k";for(I a:s.k)o+=" "+to_string(a);for(auto&f:s.f){o+=" | "+to_string(f.j)+":";for(I a:f.v)o+=" "+to_string(a);}return o;}
int main(int c,char**v){q=atoi(v[1]);rng.seed(atoi(v[2]));long NL=atol(v[3]),NR=atol(v[4]);bool m7=!strcmp(v[5],"t7");inv_.assign(q,0);for(I a=1;a<q;a++)for(I b=1;b<q;b++)if(a*b%q==1)inv_[a]=b;
 auto inv=[&](int a){return inv_[a%q];};G.assign(10,V(10,0));for(int a=1;a<=9;a++)for(int b=1;b<=9;b++){if(a+b>16)continue;/* int (1-t)^a t^b */long s=0;I bin=1;for(int i=0;i<=a;i++){long t=(long)bin*(((b+i+1)%q)?inv(b+i+1):0);s=md(i%2?s-t:s+t);if(i<a)bin=bin*md(a-i)%q*inv(i+1)%q;}G[a][b]=s;}
 unordered_multimap<u64,pair<int,u64>> H;vector<St> L;set<u64> seen;long att=0;time_t t0=time(0);
 while((long)L.size()<NL){att++;auto w=m7?t7():gen10();w=step(w,8,true,true,{{6,1},{7,4},{8,7}});w=step(w,8,true,true,{{6,0},{7,3},{8,6}});for(auto&s:w){M a=U(s,7),b=U(s,8);rref(a,7);rref(b,8);u64 h=hsh(a)*31+hsh(b);if(!seen.insert(h).second)continue;H.insert({h,{(int)L.size(),0}});L.push_back(s);}if(att>20*NL)break;}
 fprintf(stderr,"left %zu different, samples %ld, %ld s\n",L.size(),att,(long)(time(0)-t0));long nr=0,hit=0;FILE*f=fopen(v[6],"w");if(c>7)rng.seed(1000003ULL*atoi(v[7])+17);
 while(nr<NR){auto w=gen10();w=step(w,8,true,true,{{6,1},{7,4},{8,7}});w=step(w,8,true,true,{{6,0},{7,3},{8,6}});vector<St> z;for(auto&s:w){vector<St> o=step({s},8,false,true,{{7,2},{8,5}},true);z.insert(z.end(),o.begin(),o.end());}
  for(auto&s:z){nr++;M a=perp(U(s,8),8,7),b=perp(U(s,7),7,8);if(a.size()!=3||b.size()!=6)continue;rref(a,7);rref(b,8);u64 h=hsh(a)*31+hsh(b);auto r=H.equal_range(h);for(auto i=r.first;i!=r.second;++i){St&l=L[i->second.first];int cm=0;for(size_t p=4;p<l.x.size();p++)for(size_t g=4;g<s.x.size();g++)if((l.x[p]+s.x[g])%q==1)cm++;for(size_t p=4;p<l.x.size();p++)if(l.x[p]==1)cm++;for(size_t g=4;g<s.x.size();g++)if(s.x[g]==1)cm++;hit++;fprintf(f,"common %d\nL %s\nR %s\n",cm,pr(l).c_str(),pr(s).c_str());fflush(f);}}}
 fprintf(stderr,"right %ld, matches %ld, expected about %.2f (q^9), %ld s\n",nr,hit,(double)L.size()*nr/pow(q,9),(long)(time(0)-t0));}
