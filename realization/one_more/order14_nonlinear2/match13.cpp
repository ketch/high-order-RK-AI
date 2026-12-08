// Type T2 against right halves with 13 stages (output "H ..." lines of halves13, labels on).   match13 q file.out
// Left part: stages 1..12.  omega = weight of the one-dimensional space U_6(13) of the right half.  See NOTES.md, Section 2.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <set>
#include <map>
#include <algorithm>
using namespace std; typedef long long ll; typedef vector<ll> V; typedef vector<V> Mat;
static ll p; static V inv_;
static ll md(ll a){ a%=p; return a<0?a+p:a; }
static int rref(Mat&M,int n,vector<int>&pv){ int r=0; pv.clear(); for(int c=0;c<n&&r<(int)M.size();c++){ int q=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){q=i;break;} if(q<0) continue; swap(M[q],M[r]); ll iv=inv_[M[r][c]]; for(auto&v:M[r]) v=v*iv%p; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ ll f=p-M[i][c]; for(size_t k=0;k<M[i].size();k++) M[i][k]=(M[i][k]+f*M[r][k])%p; } pv.push_back(c); r++; } return r; }
static Mat nul(Mat M,int n){ vector<int> q; int r=rref(M,n,q); vector<char> is(n,0); for(int c:q) is[c]=1; Mat N; for(int f=0;f<n;f++) if(!is[f]){ V v(n,0); v[f]=1; for(int i=0;i<r;i++) v[q[i]]=md(-M[i][f]); N.push_back(v);} return N; }
static bool solve(Mat M,int n,V&x){ vector<int> q; int r=rref(M,n+1,q); if(r!=n||q.back()==n) return false; x.resize(n); for(int i=0;i<n;i++) x[i]=M[i][n]; return true; }
static V mul(const V&a,const V&b){ V r(a.size()+b.size()-1,0); for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++) r[i+j]=(r[i+j]+a[i]*b[j])%p; return r; }
static ll ev(const V&a,ll x){ ll r=0; for(int i=(int)a.size()-1;i>=0;i--) r=(r*x+a[i])%p; return r; }
static V J(const V&a){ V r(a.size()+1,0); for(size_t i=0;i<a.size();i++) r[i+1]=a[i]*inv_[i+1]%p; return r; }
static ll ap(const V&m,const V&f){ ll s=0; for(size_t i=0;i<f.size();i++) if(f[i]) s+=m[i]*f[i]%p; return s%p; }
struct Sol{ ll d,k,w0,wp,w1,w2,w3; };
// all left parts for the functional n (moments n[1..7] of nu_12)
static vector<Sol> left(const V&n){ vector<Sol> out; V q1(7,0); for(int j=1;j<=6;j++) q1[j]=n[j+1]*inv_[j+1]%p;
  for(ll w3=1;w3<p;w3++){ V q2(7,0); for(int j=1;j<=6;j++) q2[j]=md(n[j+1]-w3*n[j]);
    Mat L; for(int e=0;e<2;e++) for(auto*q:{&q1,&q2}){ V r(5); for(int i=0;i<4;i++) r[i]=(*q)[i+1+e]; r[4]=md(-(*q)[5+e]); L.push_back(r);} V pi; if(!solve(L,4,pi)) continue; pi.push_back(1);
    vector<ll> R; for(ll x=1;x<p&&R.size()<4;x++) if(!ev(pi,x)) R.push_back(x); if(R.size()<4) continue; if(count(R.begin(),R.end(),w3)) continue;
    for(int z=0;z<4;z++){ ll w2=R[z]; vector<ll> O; for(int i=0;i<4;i++) if(i!=z) O.push_back(R[i]);
      V a={0,1}; for(ll x:O) a=mul(a,{md(-x),1}); V b=mul(a,{0,1}); V Ja=J(a),Jb=J(b); ll a1=ap(q1,Ja),a2=ap(q2,Ja),b1=ap(q1,Jb),b2=ap(q2,Jb); if(md(a1*b2%p-a2*b1%p)) continue;
      for(int u=0;u<3;u++) for(int v=0;v<3;v++) if(u!=v){ ll w0=O[u],wp=O[v],w1=O[3-u-v];
        ll e1=ap(q1,a),e2=ap(q2,a); if(!e1&&!e2) continue; V l1(7); for(int j=0;j<7;j++) l1[j]=md(e2*q1[j]%p-e1*q2[j]%p);
        V b0=mul(mul({0,1},{md(-w0),1}),{md(-wp),1}); V G[3]; ll v_[3]; for(int i=0;i<3;i++){ G[i]=b0; for(int k=0;k<i;k++) G[i]=mul(G[i],{0,1}); v_[i]=ap(l1,J(G[i])); } int q=-1; for(int i=0;i<3;i++) if(v_[i]) q=i; if(q<0) continue; vector<V> H; for(int i=0;i<3;i++) if(i!=q){ V f(6,0); for(size_t j=0;j<G[i].size();j++) f[j]=md(f[j]+v_[q]*G[i][j]); for(size_t j=0;j<G[q].size();j++) f[j]=md(f[j]-v_[i]*G[q][j]); H.push_back(f); }
        ll hf=inv_[2]; for(ll d=1;d<p;d++){ V c3=mul(mul({0,1},{md(-d),1}),{md(-d*hf),1}); ll A0=ev(J(mul(c3,{0,1})),w0),A1=ev(J(c3),w0); if(!A1) continue; ll k=A0*inv_[A1]%p; if(!k||k==d) continue;
          ll r=k*inv_[d]%p; ll aa=r*r%p*r%p*md(6*r*r%p-15*r+10)%p; bool ok=true; for(auto&f:H) if(md(ev(f,k)-aa*ev(f,d)%p)) ok=false; if(!ok) continue;
          set<ll> s={0,w0,wp,w1,w2,w3,d,k}; if(s.size()==8) out.push_back({d,k,w0,wp,w1,w2,w3}); } } } }
  return out; }
int main(int ac,char**av){ p=atoi(av[1]); inv_.assign(p,0); inv_[1]=1; for(ll i=2;i<p;i++) inv_[i]=(p-p/i)*inv_[p%i]%p;
  V fac(20,1); for(int i=1;i<20;i++) fac[i]=fac[i-1]*(i%p)%p; ll G[8][9]; for(int i=1;i<=7;i++)for(int j=1;j<=7;j++) G[i][j]=fac[i]*fac[j]%p*inv_[fac[i+j+1]]%p;
  map<V,vector<Sol>> memo; map<V,int> done; FILE*f=fopen(av[2],"r"); static char buf[8192]; ll nl=0,nd1=0,nsol=0,nclean=0;
  while(fgets(buf,8192,f)){ if(buf[0]!='H') continue; nl++; string s(buf); vector<string> P; size_t b=0; while(1){ size_t e=s.find('|',b); P.push_back(s.substr(b,e==string::npos?e:e-b)); if(e==string::npos) break; b=e+1; }
    vector<ll> nd; vector<int> od; { char*c=strdup(P[0].c_str()); int i=0; for(char*x=strtok(c," \n");x;x=strtok(0," \n"),i++) if(i>=2){ od.push_back(atoi(x)); nd.push_back(atoi(strchr(x,':')+1)); } free(c); }
    auto nums=[&](const string&t){ V v; char*c=strdup(t.c_str()); for(char*x=strtok(c," \n");x;x=strtok(0," \n")) if(*x!='c') v.push_back(atoi(x)); free(c); return v; };
    int ns=nd.size(); Mat fn; for(int i=0;i<ns;i++) fn.push_back(nums(P[1+i])); V cs=nums(P[1+ns]);
    for(ll c:cs){ Mat M; for(int i=0;i<ns;i++) if(od[i]>=6){ V v(6); ll pw=1; for(int j=0;j<6;j++){ pw=pw*c%p; v[j]=fn[i][j]*pw%p; } M.push_back(v);} Mat U=nul(M,6); if(U.size()!=1) continue; nd1++;
      V n(8,0); for(int j=1;j<=7;j++){ ll x=0; for(int i=1;i<=6;i++) x+=U[0][i-1]*G[i][j]%p; n[j]=x%p; } int q=0; while(q<8&&!n[q]) q++; ll iv=inv_[n[q]]; for(auto&x:n) x=x*iv%p;
      if(!memo.count(n)) memo[n]=left(n); for(auto&S:memo[n]){ // right nodes
        V key={c}; key.insert(key.end(),nd.begin(),nd.end()); for(ll x:{S.d,S.k,S.w0,S.wp,S.w1,S.w2,S.w3}) key.push_back(x); if(done[key]++) continue; nsol++;
        set<ll> Rn={1}; for(ll x:nd) Rn.insert(md(1-c*x)); bool cl=true; for(ll x:{0LL,S.d,S.k,S.w0,S.wp,S.w1,S.w2,S.w3}) if(Rn.count(x)) cl=false; nclean+=cl;
        printf("SOL %s c %lld d %lld k %lld w0 %lld wp %lld w1 %lld w2 %lld w3 %lld |",cl?"clean":"common",c,S.d,S.k,S.w0,S.wp,S.w1,S.w2,S.w3); for(int i=0;i<ns;i++) printf(" %d:%lld",od[i],nd[i]); for(int i=0;i<ns;i++){ printf(" |"); for(ll x:fn[i]) printf(" %lld",x);} printf("\n"); } } }
  ll nw=memo.size(); printf("q %lld: lines %lld, with dim U_6(13)=1: %lld, different weights %lld, solutions %lld, without common nodes %lld\n",p,nl,nd1,nw,nsol,nclean); }
