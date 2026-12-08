// Type T2 x D0 modulo primes by elimination.  d0modp pmin pmax
// Right end D0: weights (1-t)^3 (h-t)^2 P_1.  Output: all solutions with data in F_p (see NOTES.md, Section 2).
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <set>
#include <algorithm>
using namespace std; typedef long long ll; typedef vector<ll> V; typedef vector<V> Mat;
static ll p; static V inv_;
static ll md(ll a){ a%=p; return a<0?a+p:a; }
static int rref(Mat&M,int n,vector<int>&pv){ int r=0; pv.clear(); for(int c=0;c<n&&r<(int)M.size();c++){ int q=-1; for(int i=r;i<(int)M.size();i++) if(M[i][c]){q=i;break;} if(q<0) continue; swap(M[q],M[r]); ll iv=inv_[M[r][c]]; for(auto&v:M[r]) v=v*iv%p; for(int i=0;i<(int)M.size();i++) if(i!=r&&M[i][c]){ ll f=p-M[i][c]; for(size_t k=0;k<M[i].size();k++) M[i][k]=(M[i][k]+f*M[r][k])%p; } pv.push_back(c); r++; } return r; }
static int rk(Mat M,int n){ vector<int> q; return rref(M,n,q); }
static bool solve(Mat M,int n,V&x){ vector<int> q; int r=rref(M,n+1,q); if(r!=n||q.back()==n) return false; x.resize(n); for(int i=0;i<n;i++) x[i]=M[i][n]; return true; }
static V mul(const V&a,const V&b){ V r(a.size()+b.size()-1,0); for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++) r[i+j]=(r[i+j]+a[i]*b[j])%p; return r; }
static ll ev(const V&a,ll x){ ll r=0; for(int i=(int)a.size()-1;i>=0;i--) r=(r*x+a[i])%p; return r; }
static V J(const V&a){ V r(a.size()+1,0); for(size_t i=0;i<a.size();i++) r[i+1]=a[i]*inv_[i+1]%p; return r; }
static ll ap(const V&m,const V&f){ ll s=0; for(size_t i=0;i<f.size();i++) s+=m[i]*f[i]%p; return s%p; }   // moments m[0..]
int main(int ac,char**av){ for(p=atoi(av[1]);p<=atoi(av[2]);p++){ bool pr=p>=17; for(ll d=2;d*d<=p;d++) if(p%d==0) pr=false; if(!pr) continue;
  inv_.assign(p,0); inv_[1]=1; for(ll i=2;i<p;i++) inv_[i]=(p-p/i)*inv_[p%i]%p;
  ll nrt=0,nA=0,nsol=0,ngood=0;
  for(ll h=0;h<p;h++){ if(h==1) continue; V w={1}; for(int i=0;i<3;i++) w=mul(w,{1,p-1}); for(int i=0;i<2;i++) w=mul(w,{h,p-1});
    V m(12); bool bad=false; for(int j=0;j<12;j++){ ll s=0; for(size_t i=0;i<w.size();i++){ if((ll)(i+j+1)>=p){ if(w[i]&&(i+j+1)%p==0) bad=true; } s+=w[i]*inv_[(i+j+1)%p]%p; } m[j]=s%p; }  // moments of w: int w t^j
    // functional with weight (a+bt)w : moments a m[j]+b m[j+1]
    auto om=[&](ll a,ll b){ V r(10); for(int j=0;j<10;j++) r[j]=(a*m[j]+b*m[j+1])%p; return r; };
    auto OJ=[&](const V&x){ V r(9); for(int j=0;j<9;j++) r[j]=x[j+1]*inv_[j+1]%p; return r; };   // f -> nu(Jf)
    auto OT=[&](const V&x){ return V(x.begin()+1,x.end()); };
    auto cut=[&](const V&x){ return V(x.begin()+1,x.begin()+7); };
    for(ll o=0;o<=p;o++){ V n1=o<p?om(1,o):om(0,1), n2=o<p?om(0,1):om(1,0); V j1=OJ(n1),t1=OT(n1),j2=OJ(n2),t2=OT(n2);
      Mat S={cut(n1),cut(j1),cut(t1),cut(j2)}; if(rk(S,6)>3) continue; Mat S3={cut(n1),cut(j1),cut(t1)}; if(rk(S3,6)<3) continue; nrt++;
      // w4: t2 - w4 n2 in <n1,j1,t1>
      vector<ll> W4; for(ll y=0;y<p;y++){ V x(6); for(int j=0;j<6;j++) x[j]=md(t2[j+1]-y*n2[j+1]); Mat S4=S3; S4.push_back(x); if(rk(S4,6)==3) W4.push_back(y); }
      if(W4.empty()) continue;
      for(ll w3=0;w3<p;w3++){ V q1=j1,q2(9); for(int j=0;j<9;j++) q2[j]=md(t1[j]-w3*n1[j]);
        Mat L; for(int e=0;e<2;e++) for(auto*q:{&q1,&q2}){ V r(5); for(int i=0;i<4;i++) r[i]=(*q)[i+1+e]; r[4]=md(-(*q)[5+e]); L.push_back(r);} V pi; if(!solve(L,4,pi)) continue; pi.push_back(1);
        vector<ll> R; for(ll x=1;x<p&&R.size()<4;x++) if(!ev(pi,x)) R.push_back(x); if(R.size()<4) continue;
        for(int z=0;z<4;z++){ ll w2=R[z]; vector<ll> O; for(int i=0;i<4;i++) if(i!=z) O.push_back(R[i]);
          V a={0,1}; for(ll x:O) a=mul(a,{md(-x),1}); V b=mul(a,{0,1}); V Ja=J(a),Jb=J(b); ll a1=ap(q1,Ja),a2=ap(q2,Ja),b1=ap(q1,Jb),b2=ap(q2,Jb); if(md(a1*b2%p-a2*b1%p)) continue; nA++;
          for(int u=0;u<3;u++) for(int v=0;v<3;v++) if(u!=v){ ll w0=O[u],wp=O[v],w1=O[3-u-v];
            // L1 in <q1,q2> without delta_{w2}: kills t(t-w0)(t-wp)(t-w1)
            V g={0,1}; for(ll x:{w0,wp,w1}) g=mul(g,{md(-x),1}); ll e1=ap(q1,g),e2=ap(q2,g); if(!e1&&!e2) continue; V l1(9); for(int j=0;j<9;j++) l1[j]=md(e2*q1[j]%p-e1*q2[j]%p);
            V b0=mul(mul({0,1},{md(-w0),1}),{md(-wp),1}); V G[3]; ll v_[3]; for(int i=0;i<3;i++){ G[i]=b0; for(int k=0;k<i;k++) G[i]=mul(G[i],{0,1}); v_[i]=ap(l1,J(G[i])); } int q=-1; for(int i=0;i<3;i++) if(v_[i]) q=i; if(q<0) continue; vector<V> H; for(int i=0;i<3;i++) if(i!=q){ V f(6,0); for(size_t j=0;j<G[i].size();j++) f[j]=md(f[j]+v_[q]*G[i][j]); for(size_t j=0;j<G[q].size();j++) f[j]=md(f[j]-v_[i]*G[q][j]); H.push_back(f); }
            ll hf=inv_[2]; for(ll d=1;d<p;d++){ // J[t(t-d)(t-d/2)(t-k)](w0)=0, linear in k
              V c3=mul(mul({0,1},{md(-d),1}),{md(-d*hf),1}); ll A0=ev(J(mul(c3,{0,1})),w0),A1=ev(J(c3),w0); if(!A1) continue; ll k=A0*inv_[A1]%p; if(!k||k==d) continue;
              ll r=k*inv_[d]%p; ll aa=r*r%p*r%p*md(6*r*r%p-15*r+10)%p; bool ok=true; for(auto&f:H) if(md(ev(f,k)-aa*ev(f,d)%p)) ok=false; if(!ok) continue;
              for(ll w4:W4){ nsol++; set<ll> s={0,w0,wp,w1,w2,w3,w4,d,k}; bool good=s.size()==9; ngood+=good; printf("SOL p %lld h %lld o %lld d %lld k %lld w0 %lld wp %lld w1 %lld w2 %lld w3 %lld w4 %lld %s%s\n",p,h,o,d,k,w0,wp,w1,w2,w3,w4,good?"good":"equal",W4.size()>1?" w4free":""); } } } } } } }
  printf("p %lld: (h,o) %lld  E_A points %lld  solutions %lld  good %lld\n",p,nrt,nA,nsol,ngood); fflush(stdout); } }
