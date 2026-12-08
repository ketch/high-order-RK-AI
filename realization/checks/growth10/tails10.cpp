// tails10.cpp P D MODE [PART NPARTS [nodiag]]   (own program; tail2.cpp was not read before it was written)
// States with b = 2: W = U_k, W1 = U_(k+1), dim W1 = dim W + 2, polynomials over F_P, degree <= D < P, value 0 at 0. Built backwards.
// The state before a new stage with node c is W+<y>, W1+<y> with y not in W1, (t-c)y in W1, Jy in W1.
// MODE A: start W = 0, W1 = E, every plane E in V_D.   MODE B: start W = <t^d>, W1 = <t^d,t^(d+1),u> (a down stage comes next), every u.
//   MODE C: as A with at least one new stage, faster: the last new stage (node c) kills <v>, so E = <Jv,(t-c)v>; every v, c in {0,1} (scaling of t);
//   if v = t^a, c = 0 these are dependent and E = <t^(a+1),u> with every u.
// (Q5) is imposed: t is diagonalizable on the quotient (not with the option nodiag, a control).
// Checks: L3  nodes != 0 used at states with dim W >= 2 are equal.   L4  dim W <= 4.
//   L4x counts the states (MODE A) with a monomial space W on the way and last node != 0 (the notes say: impossible).
//   L5  closure of the functionals allowed by (3.1), every node: dimension < dim W1 if dim W >= 3 and W contains no monomial.
//       control: for dim W = 2 the closure is everything for some W without monomials.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
using namespace std; typedef vector<int> V; typedef vector<V> M; int P,D; int inv_[200]; bool modeB;
int md(long a){a%=P;return a<0?a+P:a;}
int reduce(M&A,vector<int>&pv){int r=0,n=A.empty()?0:A[0].size();pv.clear();for(int c=n-1;c>=0&&r<(int)A.size();c--){int i=r;while(i<(int)A.size()&&!A[i][c])i++;if(i==(int)A.size())continue;swap(A[i],A[r]);int f=inv_[A[r][c]];if(f!=1)for(int&y:A[r])y=y*f%P;for(int j=0;j<(int)A.size();j++)if(j!=r&&A[j][c]){int g=P-A[j][c];for(int q=0;q<n;q++)A[j][q]=(A[j][q]+g*A[r][q])%P;}pv.push_back(c);r++;}A.resize(r);return r;}
int rk(M A){vector<int>p;return A.empty()?0:reduce(A,p);}
M kernel(M A,int n){vector<int>pv;if(!A.empty())reduce(A,pv);vector<char>ip(n,0);for(int c:pv)ip[c]=1;M K;for(int c=0;c<n;c++)if(!ip[c]){V u(n,0);u[c]=1;for(size_t i=0;i<pv.size();i++)u[pv[i]]=md(-A[i][c]);K.push_back(u);}return K;}
V J(const V&a){V b(a.size()+1,0);for(size_t i=0;i+1<b.size();i++)if(a[i])b[i+1]=a[i]*inv_[i+1]%P;return b;}   // length grows by one
V T(const V&a,int c){V b(a.size()+1,0);for(size_t i=0;i<a.size();i++){b[i+1]=(b[i+1]+a[i])%P;b[i]=md(b[i]-(long)c*a[i]);}return b;}
bool isin(const M&R,const vector<int>&pv,V v){if((int)v.size()>D+1){if(v[D+1])return false;v.resize(D+1);}for(size_t i=0;i<pv.size();i++)if(v[pv[i]]){int g=P-v[pv[i]];for(int q=0;q<=D;q++)v[q]=(v[q]+g*R[i][q])%P;}for(int a:v)if(a)return false;return true;}
bool monom(const M&W){M A=W;vector<int>p;reduce(A,p);for(auto&r:A){int s=0;for(int a:r)s+=a!=0;if(s!=1)return false;}return true;}
bool hasmon(const M&W){M A=W;vector<int>p;reduce(A,p);for(int c=0;c<=D;c++){V u(D+1,0);u[c]=1;if(isin(A,p,u))return true;}return false;}
map<int,long> cnt;long badL3=0,badL4=0,L4x=0,badL5=0,ctl2=0,n2=0,n3=0;int maxcl=0;set<vector<int>> pat4;
V coord(const M&B,V v){v.resize(D+1);int m=B.size();M E;for(int j=0;j<=D;j++){V e(m+1);for(int i=0;i<m;i++)e[i]=B[i][j];e[m]=md(-v[j]);E.push_back(e);}M K=kernel(E,m+1);for(auto&k:K)if(k[m]){V r(m);for(int i=0;i<m;i++)r[i]=k[i]*inv_[k[m]]%P;return r;}puts("coord");exit(1);}
int closure(const M&W,const M&W1){int x=W.size(),n=W1.size();M w,jw,tw;for(auto&u:W){w.push_back(coord(W1,u));jw.push_back(coord(W1,J(u)));tw.push_back(coord(W1,T(u,0)));}M S;vector<int>pv;for(;;){int old=S.size();M N=S;for(int c=0;c<P;c++){int s=S.size();M E;for(int a=0;a<x;a++){V e1(n+s,0),e2(n+s,0),e3(n+s,0);for(int i=0;i<n;i++){e1[i]=md(tw[a][i]-(long)c*w[a][i]);e2[i]=jw[a][i];}for(int q=0;q<s;q++){long g=0,h=0;for(int i=0;i<n;i++){g+=S[q][i]*w[a][i];h+=(long)S[q][i]*(jw[a][i]+tw[a][i]);}e2[n+q]=md(-g);e3[n+q]=md(h-c*(g%P));}E.push_back(e1);E.push_back(e2);if(s)E.push_back(e3);}for(auto&k:kernel(E,n+s))N.push_back(V(k.begin(),k.begin()+n));}reduce(N,pv);S=N;if((int)S.size()==old)return old;}}
M E0,W0;bool DIAG=true;   // (Q5): t is diagonalizable on W/W0 = W1/E0, (E0,W0) the starting state
bool diag(const M&W){int x=W.size(),s=0;M R=E0;vector<int>pv;reduce(R,pv);for(int c=0;c<P;c++){M res;for(auto&u:W){V z=T(u,c);z.resize(D+1);for(size_t i=0;i<pv.size();i++)if(z[pv[i]]){int g=P-z[pv[i]];for(int q=0;q<=D;q++)z[q]=(z[q]+g*R[i][q])%P;}res.push_back(z);}s+=x-rk(res)-(int)W0.size();}return s==x-(int)W0.size();}
void rec(const M&W,const M&W1,vector<int>&nodes,bool mon){int x=W.size();if(DIAG&&!nodes.empty()&&!diag(W))return;cnt[x]++;
 if(x>=(modeB?1:1)&&!nodes.empty()){int X=0;bool bad=false;for(size_t i=0;i<nodes.size();i++){int dim=(modeB?1:0)+(int)i+1;if(dim>=2&&nodes[i]){if(X&&X!=nodes[i])bad=true;X=nodes[i];}}if(bad)badL3++;}
 if(x>4)badL4++;if(!modeB&&x>=1){if(x>=2&&monom(W))mon=true;if(mon&&nodes[0])L4x++;}
 if(x==4)pat4.insert(nodes);
 if(x>=2&&!hasmon(W)){int c=closure(W,W1);if(x==2){n2++;if(c==4)ctl2++;}else{n3++;if(c>maxcl)maxcl=c;if(c>=x+2)badL5++;}}
 M R=W1;vector<int>pv;reduce(R,pv);int n=R.size();
 for(int c=0;c<P;c++){ // y = e/(t-c), e in W1, e(c) = 0 (and for c = 0: y(0) = 0), Jy in W1
  M Es;V val(n),val2(n);for(int i=0;i<n;i++){long s=0;for(int j=D;j>=0;j--)s=(s*c+R[i][j])%P;val[i]=s;val2[i]=R[i][1];}M q;q.push_back(c?val:val2);M K=kernel(q,n);if(K.empty())continue;
  M ys;for(auto&k:K){V e(D+1,0);for(int i=0;i<n;i++)if(k[i])for(int j=0;j<=D;j++)e[j]=(e[j]+k[i]*R[i][j])%P;V y(D+1,0);int carry=0;for(int j=D;j>=1;j--){carry=(e[j]+carry*c)%P;y[j-1]=carry;}ys.push_back(y);}
  // linear condition: J(sum la y) reduced modulo W1 is 0
  M res;for(auto&y:ys){V z=J(y);z.resize(D+1);for(size_t i=0;i<pv.size();i++)if(z[pv[i]]){int g=P-z[pv[i]];for(int s=0;s<=D;s++)z[s]=(z[s]+g*R[i][s])%P;}res.push_back(z);}
  M E;for(int j=0;j<=D;j++){V e(ys.size());bool nz=false;for(size_t i=0;i<ys.size();i++){e[i]=res[i][j];nz|=e[i]!=0;}if(nz)E.push_back(e);}
  M L=kernel(E,ys.size());M Y=W;for(auto&l:L){V y(D+1,0);for(size_t i=0;i<ys.size();i++)if(l[i])for(int j=0;j<=D;j++)y[j]=(y[j]+l[i]*ys[i][j])%P;M Z=Y;Z.push_back(y);if(rk(Z)>(int)Y.size())Y=Z;}
  int m=Y.size()-x;if(m<=0)continue;long tot=1;for(int i=0;i<m;i++)tot*=P;
  for(long v=1;v<tot;v++){long u=v;V la(m);int lead=-1;for(int i=0;i<m;i++){la[i]=u%P;u/=P;if(la[i])lead=i;}if(la[lead]!=1)continue;V y(D+1,0);for(int i=0;i<m;i++)for(int j=0;j<=D;j++)y[j]=(y[j]+la[i]*Y[x+i][j])%P;if(isin(R,pv,y))continue;M a=W,b=W1;a.push_back(y);b.push_back(y);nodes.push_back(c);rec(a,b,nodes,mon);nodes.pop_back();}}}
int main(int ac,char**av){P=atoi(av[1]);D=atoi(av[2]);modeB=av[3][0]=='B';bool modeC=av[3][0]=='C';int part=ac>4?atoi(av[4]):0,np=ac>5?atoi(av[5]):1;for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;vector<int>nodes;if(ac>6)DIAG=false;long id=0,starts=0;
 auto go=[&](const V&v,int c,const M&E){starts++;E0=E;W0=M();M w1=E;w1.push_back(v);if(rk(w1)<3)return;nodes={c};rec(M{v},w1,nodes,false);nodes.clear();};
 if(modeC){long tot=1;for(int j=1;j<D;j++)tot*=P;for(long q=1;q<tot;q++){if((id++)%np!=part)continue;V v(D+1,0);long w=q;int lead=0,nz=0;for(int j=1;j<D;j++){v[j]=w%P;w/=P;if(v[j])lead=v[j],nz++;}if(lead!=1)continue;
   for(int c=0;c<2;c++){V a=J(v),b=T(v,c);a.resize(D+1);b.resize(D+1);if(nz==1&&c==0)continue;go(v,c,M{a,b});}}
  if(part==0)for(int a=1;a<D;a++){tot*=1;long t2=1;for(int j=1;j<=D;j++)t2*=P;for(long q=1;q<t2;q++){V u(D+1,0),v(D+1,0),e(D+1,0);long w=q;int lead=0;for(int j=1;j<=D;j++){u[j]=w%P;w/=P;if(u[j])lead=u[j];}if(lead!=1||u[a+1]||u[a])continue;v[a]=1;e[a+1]=1;go(v,0,M{e,u});}}}
 else if(!modeB){for(int p=1;p<=D;p++)for(int q=p+1;q<=D;q++){vector<pair<int,int>>fr;for(int j=p+1;j<=D;j++)if(j!=q)fr.push_back({0,j});for(int j=q+1;j<=D;j++)fr.push_back({1,j});long tot=1;for(size_t i=0;i<fr.size();i++)tot*=P;for(long v=0;v<tot;v++){if((id++)%np!=part)continue;M E(2,V(D+1,0));E[0][p]=E[1][q]=1;long u=v;for(auto&f:fr){E[f.first][f.second]=u%P;u/=P;}starts++;E0=E;W0=M();rec(M(),E,nodes,false);}}}
 else for(int d=1;d<D;d++){vector<int>fr;for(int j=1;j<=D;j++)if(j!=d&&j!=d+1)fr.push_back(j);long tot=1;for(size_t i=0;i<fr.size();i++)tot*=P;for(long v=1;v<tot;v++){if((id++)%np!=part)continue;V u(D+1,0);long w=v;int lead=0;for(int j:fr){u[j]=w%P;w/=P;if(u[j])lead=u[j];}if(lead!=1)continue;V a(D+1,0),b(D+1,0);a[d]=1;b[d+1]=1;starts++;E0=M{a,b,u};W0=M{a};rec(M{a},M{a,b,u},nodes,false);}}
 printf("P=%d D=%d mode %s part %d/%d: starts %ld; states by dim W:",P,D,av[3],part,np,starts);for(auto&c:cnt)printf(" %d:%ld",c.first,c.second);
 printf("\n  violations L3 %ld, L4 %ld, L5 %ld (of %ld states, largest closure %d); control: planes without monomials %ld, closure everything %ld; L4x %ld\n  node patterns (last stage first) with dim W = 4:",badL3,badL4,badL5,n3,maxcl,n2,ctl2,L4x);int i=0;for(auto&p:pat4){if(i++>=8)break;printf(" (");for(int a:p)printf(" %d",a);printf(" )");}printf(" ... %zu patterns\n",pat4.size());}
