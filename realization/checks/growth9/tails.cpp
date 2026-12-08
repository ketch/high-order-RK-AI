// tails.cpp  P j [planes]   Exhaustive test of Lemmas 1, 2, 3 of the notes over F_P (all nodes in F_P, j+3 < P).
// Closure of Q_L(S): start with W = 0; add every functional f on Q_L(S) for which there are a node c and g in W with
//   f((t-c)y) = 0 and f(Jy) = g(y) for all y in Q_(L-1)(S);  repeat until W is stable.  "complete": W is the whole dual space.
// Lemma 1, 2: v in V_j: if dim Q_2(v) <= 5, the closure of Q_3(v) is never complete; v = t^a: the closure of Q_2(v) is never complete.
// Lemma 3: planes U in V_j with dim Q_1(U) <= 4: (a) closure of Q_2(U) complete => JU has the form in (a); (b) closure of Q_3(v) never complete, v in U.
// Controls: the same without the bound on the dimension.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>
using namespace std; int P,inv_[64]; const int D=10; typedef array<int,D> F; typedef vector<F> S; // F: coefficients of t^1..t^10
int md(int a){a%=P;return a<0?a+P:a;}
F T(const F&f){F g{};for(int i=0;i+1<D;i++)g[i+1]=f[i];return g;}
F J(const F&f){F g{};for(int i=0;i+1<D;i++)if(f[i])g[i+1]=md(f[i]*inv_[(i+2)%P]);return g;}
F dt(const F&f,int x){F g{};for(int i=0;i<D;i++){int c=md((i+1)*f[i]);g[i]=md(g[i]+c);if(i>0)g[i-1]=md(g[i-1]-x*c);}return g;} // (t-x)f' without its constant term
int dt0(const F&f,int x){return md(-x*f[0]);}
int ech(vector<vector<int>>&M,int n){int r=0;for(int c=0;c<n&&r<(int)M.size();c++){int p=-1;for(int i=r;i<(int)M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);int q=inv_[M[r][c]];for(auto&a:M[r])a=md(a*q);for(int i=0;i<(int)M.size();i++)if(i!=r&&M[i][c]){int f=M[i][c];for(size_t j=0;j<M[i].size();j++)M[i][j]=md(M[i][j]-f*M[r][j]);}r++;}M.resize(r);return r;}
struct Basis{S b;vector<int>pv; // reduced, for coordinates
  bool add(F f){for(size_t i=0;i<b.size();i++)if(f[pv[i]]){int c=f[pv[i]];for(int j=0;j<D;j++)f[j]=md(f[j]-c*b[i][j]);}int p=-1;for(int j=0;j<D;j++)if(f[j]){p=j;break;}if(p<0)return false;int q=inv_[f[p]];for(int&a:f)a=md(a*q);for(auto&g:b)if(g[p]){int c=g[p];for(int j=0;j<D;j++)g[j]=md(g[j]-c*f[j]);}b.push_back(f);pv.push_back(p);return true;}
  vector<int> co(const F&f)const{vector<int>c(b.size());for(size_t i=0;i<b.size();i++)c[i]=f[pv[i]];return c;}
  bool in(F f)const{for(size_t i=0;i<b.size();i++){int c=f[pv[i]];if(c)for(int j=0;j<D;j++)f[j]=md(f[j]-c*b[i][j]);}for(int a:f)if(a)return false;return true;}};
Basis Q(const S&s,int L){S cur=s;for(int i=0;i<L;i++){size_t n=cur.size();S nx=cur;for(size_t k=0;k<n;k++){nx.push_back(T(cur[k]));nx.push_back(J(cur[k]));}Basis B;for(auto&f:nx)B.add(f);cur=B.b;}Basis B;for(auto&f:cur)B.add(f);return B;}
int closure(const S&s,int L,int&dim){Basis Y=Q(s,L-1),B=Q(s,L);int n=B.b.size();dim=n;vector<vector<int>>W;
  while(true){size_t old=W.size();vector<vector<int>>N=W;
    for(int c=0;c<P;c++){int m=n+W.size();vector<vector<int>>E;                       // unknowns: f (n values on the basis of Q_L), weights of W
      for(auto&y:Y.b){F ty=T(y),jy=J(y);F a;for(int i=0;i<D;i++)a[i]=md(ty[i]-c*y[i]);auto u=B.co(a),w=B.co(jy),z=B.co(y);u.resize(m,0);E.push_back(u);w.resize(m,0);for(size_t k=0;k<W.size();k++){int v=0;for(int i=0;i<n;i++)v+=W[k][i]*z[i];w[n+k]=md(-v);}E.push_back(w);}
      ech(E,m);vector<int>pc;for(auto&r:E)for(int i=0;i<m;i++)if(r[i]){pc.push_back(i);break;}
      for(int fr=0;fr<m;fr++){bool ip=false;for(int p:pc)ip|=p==fr;if(ip)continue;vector<int>x(m,0);x[fr]=1;for(size_t i=0;i<E.size();i++)x[pc[i]]=md(-E[i][fr]);x.resize(n);N.push_back(x);}}
    ech(N,n);W=N;if(W.size()==old||(int)W.size()==n)break;}
  return W.size();}
bool formA(const F&y1,const F&y2){F a=J(y1),b=J(y2);Basis Z;Z.add(a);Z.add(b);                   // JU = <z1,z2>, t z1' = a z1-g z2, (t-x)z2' = -g'z1, x != 0
  for(int x=1;x<P;x++)for(int k=0;k<=P;k++){F z;for(int i=0;i<D;i++)z[i]=k<P?md(a[i]+k*b[i]):b[i];F w=dt(z,x);if(dt0(z,x)||!Z.in(w))continue;Basis B;B.add(z);if(!B.add(w))continue;if(Z.in(dt(w,0)))return true;}
  return false;}
int main(int ac,char**av){P=atoi(av[1]);int j=atoi(av[2]);for(int i=1;i<P;i++)for(int k=1;k<P;k++)if(i*k%P==1)inv_[i]=k;
  long np=1;for(int i=0;i<j;i++)np*=P; int dm;
  if(ac<4){map<array<int,3>,long>H;long mono=0,monoc=0;
   for(long q=1;q<np;q++){F v{};long z=q;int nz=0,first=0;for(int i=0;i<j;i++){v[i]=z%P;z/=P;if(v[i]){nz++;if(!first)first=v[i];}}if(first!=1)continue;
    if(nz==1){mono++;int c=closure({v},2,dm);monoc+=c==dm;}
    int d2=Q({v},2).b.size();int c=closure({v},3,dm);H[{d2,c,dm}]++;}
   printf("P=%d V_%d  monomials: %ld, closure of Q_2 complete: %ld\n",P,j,mono,monoc);
   for(auto&h:H)printf("   dim Q_2(v) = %d: closure %d of dim Q_3(v) = %d   %ld polynomials%s\n",h.first[0],h.first[1],h.first[2],h.second,h.first[1]==h.first[2]?(h.first[0]<6?"   *** VIOLATION":"   (complete, control)"):"");
   return 0;}
  long n=0,n4=0,comp=0,nof=0,viol=0,vb=0,nv=0,c5=0,c5f=0,t5=0,mx=0; map<int,long>hc;
  for(int p1=0;p1<j;p1++)for(int p2=p1+1;p2<j;p2++){ // reduced echelon planes: y1 = t^(p1+1)+.., y2 = t^(p2+1)+..
   vector<pair<int,int>>fr;for(int i=p1+1;i<j;i++)if(i!=p2)fr.push_back({0,i});for(int i=p2+1;i<j;i++)fr.push_back({1,i});long tot=1;for(size_t i=0;i<fr.size();i++)tot*=P;
   for(long q=0;q<tot;q++){F y[2]={};y[0][p1]=1;y[1][p2]=1;long z=q;for(auto&f:fr){y[f.first][f.second]=z%P;z/=P;}
    // t -> const t: not used
    n++;Basis B;B.add(y[0]);B.add(y[1]);B.add(T(y[0]));B.add(T(y[1]));B.add(J(y[0]));B.add(J(y[1]));int d1=B.b.size();
    if(d1<=4){n4++;int c=closure({y[0],y[1]},2,dm);hc[c]++;if(c==dm){comp++;if(!formA(y[0],y[1]))nof++;}
      for(int k=0;k<=P;k++){F v;for(int i=0;i<D;i++)v[i]=k<P?md(y[0][i]+k*y[1][i]):y[1][i];nv++;int c3=closure({v},3,dm);if(c3>mx)mx=c3;if(c3==dm)vb++;}}
    else if(d1==5&&t5<3000&&(q*7919)%101==0){t5++;int c=closure({y[0],y[1]},2,dm);if(c==dm){c5++;if(formA(y[0],y[1]))c5f++;}}
   }}
  printf("P=%d planes in V_%d: %ld; dim Q_1 <= 4: %ld; closure of Q_2(U) complete: %ld, of these without the form (a): %ld%s\n",P,j,n,n4,comp,nof,nof?"   *** VIOLATION":"");
  printf("   closure dimensions:");for(auto&h:hc)printf("  %d: %ld",h.first,h.second);printf("\n   (b) v in U: %ld, largest closure of Q_3(v): %ld, complete: %ld%s\n",nv,mx,vb,vb?"   *** VIOLATION":"");
  printf("   control, dim Q_1 = 5 (sample of %ld): closure of Q_2(U) complete: %ld (with the form (a): %ld)\n",t5,c5,c5f);
}
