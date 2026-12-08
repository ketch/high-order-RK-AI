// Own test modulo P [M] of growth12, Sections 5.2 to 5.5, with functionals only; none of the formulas (5.3), (5.4) or of 5.3, 5.5 is used.
// Data: x != y, z, eta, f1 on V_9 with f1(T-x)(T-y) = eta f1 S^2 on V_7, h1(t) = u1.  Then (5.2) fixes f2 and h1:  h1 S = f1, f2 S = (x-z)f1+f1(T-x), h1 T = z h1+f1+f2.
// Scaling: x = 1, or x = 0 and y = 1.  ALL values of y, z, eta, f1 (up to a factor), u1 in F_P.
// Kept: f1, f2, f1S, f1T, f2T independent on V_8 (K_8(17) = 0), h1 a combination of them on V_8 (K_8(18) != 0), f1, f2, h1 independent on V_9,
//       some x2 with f1,g1,g2,f2(T-x2),l1,l2 independent on V_7 (K_7(16) = 0), and dim Q_2(nu) = 6, nu the polynomial in V_7 killed by all these and f2.
// Tested: dim Q_3(nu) = 9, nu of order 1; for every c the space Phi_c of functionals ph on V_10 with phS, ph(T-c) in <f1,f2,h1> on V_9;
//   no combination of f1,f2,h1 acts as e_1 on V_9;  for c = x, y the row h2, then all h3 with h3 S in h2+<f1,f2,h1>, h3(T-c) in <f1,f2,h1>.  Control: h3(T-c) may contain h2.
// usage: ./tail5 P
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
#include <cstring>
using namespace std; typedef vector<int> V; int P; int inv_[64];
static inline int md(long a){ a%=P; return a<0?a+P:a; }
int elim(vector<V>&M,int n,vector<int>*pv=nullptr){ int r=0; if(pv)pv->clear(); for(int c=0;c<n&&r<(int)M.size();c++){ int j=r; while(j<(int)M.size()&&!M[j][c])j++; if(j==(int)M.size())continue; swap(M[r],M[j]); int f=inv_[M[r][c]];
  for(int k=c;k<n;k++)M[r][k]=M[r][k]*f%P; for(int i=0;i<(int)M.size();i++)if(i!=r&&M[i][c]){int g=M[i][c]; for(int k=c;k<n;k++)M[i][k]=md(M[i][k]-g*M[r][k]);} if(pv)pv->push_back(c); r++; } return r; }
int rk(vector<V> M,int n){ return elim(M,n); }
vector<V> nullsp(vector<V> M,int n){ vector<int> pv; elim(M,n,&pv); vector<V> out; vector<char> is(n,0); for(int c:pv)is[c]=1; for(int c=0;c<n;c++)if(!is[c]){ V v(n,0); v[c]=1; for(size_t i=0;i<pv.size();i++)v[pv[i]]=md(-M[i][c]); out.push_back(v);} return out; }
// functional on V_m: V with index i-1 for t^i
V S(const V&f){ V g(f.size()-1); for(size_t i=1;i<f.size();i++) g[i-1]=f[i]*inv_[i+1]%P; return g; }            // (fS)(t^i) = f(t^(i+1))/(i+1)
V Tm(const V&f,int c){ V g(f.size()-1); for(size_t i=0;i+1<f.size();i++) g[i]=md(f[i+1]-c*f[i]); return g; }
V cut(const V&f,int m){ return V(f.begin(),f.begin()+m); }
V J(const V&p){ V q(p.size(),0); for(size_t i=0;i+1<p.size();i++) q[i+1]=p[i]*inv_[i+2]%P; return q; }              // polynomials, index i-1 for t^i, length 10
V T(const V&p){ V q(p.size(),0); for(size_t i=0;i+1<p.size();i++) q[i+1]=p[i]; return q; }
// all (ph, coefficients) with ph S = sum A, ph(T-c) = sum B on V_9, basis rows bs (on V_9); returns null space, columns: 10 of ph, then nb, nb
vector<V> phi(const vector<V>&bs,int c){ int nb=bs.size(),n=10+2*nb; vector<V> E; for(int i=1;i<=9;i++){ V r(n,0); r[i]=inv_[i+1]; for(int b=0;b<nb;b++) r[10+b]=md(-bs[b][i-1]); E.push_back(r);
   V s(n,0); s[i]=1; s[i-1]=md(-c); for(int b=0;b<nb;b++) s[10+nb+b]=md(-bs[b][i-1]); E.push_back(s);} return nullsp(E,n); }
int main(int ac,char**av){ P=atoi(av[1]); for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv_[i]=j; map<string,long> ct; long all=0,kept=0,q5=0;
 for(int x=1;x>=0;x--)for(int y=0;y<P;y++){ if(y==x||(x==0&&y!=1))continue; for(int eta=0;eta<P;eta++){
  vector<V> E; for(int n=1;n<=7;n++){ V r(9,0); r[n+1]=md(1-(long)eta*inv_[n+1]%P*inv_[n+2]); r[n]=md(-(x+y)); r[n-1]=x*y%P; E.push_back(r);} auto B=nullsp(E,9); int nb=B.size(); long tot=1; for(int i=0;i<nb;i++)tot*=P;
  for(long q=1;q<tot;q++){ long w=q; V f1(9,0); int lead=0; for(int b=0;b<nb;b++){int c=w%P; w/=P; if(c&&!lead)lead=c; if(c)for(int i=0;i<9;i++)f1[i]=(f1[i]+c*B[b][i])%P;} if(lead!=1)continue;
   V g1=S(f1),g2=Tm(f1,x),l1=S(g1),l2=S(g2);
   for(int z=0;z<P;z++)for(int u1=0;u1<P;u1++){ all++;
    V h1(10),f2(9); h1[0]=u1; for(int i=1;i<10;i++)h1[i]=(i+1)*f1[i-1]%P; f2[0]=md(f1[0]-z*u1); for(int i=1;i<9;i++)f2[i]=(long)(i+1)*md((x-z)*f1[i-1]+g2[i-1])%P;
    // h1 T = z h1+f1+f2 on V_9
    for(int i=0;i<9;i++) if(md(h1[i+1]-z*h1[i]-f1[i]-f2[i])){ ct["ERROR h1T"]++; break; }
    V f2T=Tm(f2,0); vector<V> M={cut(f1,8),cut(f2,8),g1,g2,f2T}; vector<V> M2=M; M2.push_back(cut(h1,8)); vector<V> X=M2; int r6=elim(X,8); if(r6!=5)continue; if(rk(M,8)!=5)continue;
    if(rk({f1,f2,cut(h1,9)},9)!=3)continue; bool ok=false; for(int x2=0;x2<P&&!ok;x2++) ok = rk({cut(f1,7),cut(g1,7),cut(g2,7),cut(Tm(f2,x2),7),l1,l2},7)==6; if(!ok)continue;
    auto N=nullsp({cut(f1,7),cut(f2,7),cut(g1,7),cut(g2,7),cut(f2T,7),l1,l2},7); if(N.size()!=1){ct["nu = 0 (K_7(17) = 0)"]++; continue;}
    V nu=N[0]; nu.resize(10,0); vector<V> Q2={nu,T(nu),T(T(nu)),J(nu),T(J(nu)),J(J(nu))}; if(rk(Q2,10)!=6){q5++; continue;} kept++;
    vector<V> Q3=Q2; for(auto&p:Q2){Q3.push_back(T(p)); Q3.push_back(J(p));} ct["dim Q_3(nu) = "+to_string(rk(Q3,10))]++; ct[nu[0]?"nu of order 1":"nu of order > 1"]++; if(z==x||z==y)ct["ERROR z = x or y"]++;
    vector<V> bs={f1,f2,cut(h1,9)}; V e1(9,0); e1[0]=1; { auto Y=bs; Y.push_back(e1); if(rk(Y,9)!=4)ct["ERROR e_1 in <f1,f2,h1>"]++; }
    for(int c=0;c<P;c++){ auto F=phi(bs,c); bool a=false; for(auto&v:F)if(v[12])a=true; int d=F.size(); bool sp=(c==x||c==y);
      ct[string(sp?"c in {x,y}":"c not in {x,y}")+(c?"":", c = 0")+": dim Phi = "+to_string(d)+(a?", with a != 0":", a = 0")]++;
      if(!sp||!a)continue; V h; for(auto&v:F)if(v[12]){h=v;break;} V h2=cut(h,10); vector<V> b2=bs; b2.push_back(cut(h2,9)); if(rk(b2,9)!=4){ct["h2 dependent on V_9"]++;continue;}
      // h2 must not act as e_1 and the entry functional must be t^i nu -> c^i nu_19, J -> 0: automatic. h3: node c
      auto G=phi(b2,c); vector<V> Z; bool ctl=false; for(auto&v:G){ if(v[13])ctl=true; V r={v[13],v[17]}; Z.push_back(r);} bool bad=false; // exists combination with h2-part of S != 0 and h2-part of T-c = 0 ?
      { int n=Z.size(); vector<V> e(1,V(n)); for(int i=0;i<n;i++)e[0][i]=Z[i][1]; for(auto&k:nullsp(e,n)){ long s=0; for(int i=0;i<n;i++)s+=k[i]*Z[i][0]; if(s%P)bad=true; } }
      ct[bad?"h3 EXISTS":"no h3 over h2"]++; if(ctl)ct["control: h3 exists if h3(T-c) may contain h2"]++; }
   } } } }
 printf("P = %d: %ld data, K_8(18) != 0 with dim Q_2(nu) = 5: %ld, with dim Q_2(nu) = 6: %ld\n",P,all,q5,kept); for(auto&k:ct)printf("   %-60s %ld\n",k.first.c_str(),k.second); }
