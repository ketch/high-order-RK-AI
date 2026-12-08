// openings.cpp  P SEED SEC [K]   Openings built stage by stage from the definition of F_k, modulo P (own code; explicit A, C, eta).
// A new stage m+1 with node c, row a of A and entry h of eta (a eta = c h) has order >= k iff some row (u,1) on 2..m+1 is orthogonal to F_k.
// For fixed c this is linear in (a,h,u): a column of F_k is a pair (entries on 1..m, linear form in (a,h)), and A, C act on such pairs.
// Solutions are taken modulo copies (combinations of the stages with node c, and a = h = 0), because copies contradict minimality.
// Dimensions d_2..d_9 = 1,2,3,5,7,9,11,13 (c_4 = 1). Stages 2..9 are random; then a randomized depth-first search over all nodes.
// K: prescribes c_6 = c_7 = K (opening II).  GAMMA=1: keep only openings with N_8(q) = 0.  Claims of the notes that are tested are listed in main.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <random>
#include <ctime>
#include <map>
#include <string>
#include <algorithm>
using namespace std; typedef vector<int> V; typedef vector<V> M; int P,iv[200]; mt19937 rng; const int KM=10; // order >= 10 is not distinguished
static inline int md(long a){a%=P;return a<0?a+P:a;}
int D[]={0,0,1,2,3,5,7,9,11,13,1000};
int rref(M&A,int n,V*pv=0){int r=0;if(pv)pv->clear();for(int c=0;c<n&&r<(int)A.size();c++){int i=r;while(i<(int)A.size()&&!A[i][c])i++;if(i==(int)A.size())continue;swap(A[i],A[r]);int k=iv[A[r][c]];for(int j=c;j<n;j++)A[r][j]=A[r][j]*k%P;for(int s=0;s<(int)A.size();s++)if(s!=r&&A[s][c]){int q=P-A[s][c];for(int j=c;j<n;j++)A[s][j]=(A[s][j]+q*A[r][j])%P;}if(pv)pv->push_back(c);r++;}A.resize(r);return r;}
M null(M A,int n){V p;rref(A,n,&p);M o;vector<char>is(n,0);for(int x:p)is[x]=1;for(int f=0;f<n;f++)if(!is[f]){V v(n,0);v[f]=1;for(size_t r=0;r<p.size();r++)v[p[r]]=md(-A[r][f]);o.push_back(v);}return o;}
struct Op{int m;V c,e,o;M A;};          // stages 1..m (index 0..m-1); o = order
// bases of F_1..F_kmax as formal columns: entries on 0..m-1, then (if ext) coefficients of the form in (a_0..a_(m-1),h)
vector<M> Fspaces(const Op&s,int kmax,bool ext,int c){int m=s.m,n=ext?2*m+1:m;
  auto opA=[&](const V&x){V y(n,0);for(int i=0;i<m;i++){long z=0;for(int j=0;j<i;j++)z+=s.A[i][j]*x[j];y[i]=z%P;}if(ext)for(int j=0;j<m;j++)y[m+j]=x[j];return y;};
  auto opC=[&](const V&x){V y(n,0);for(int i=0;i<m;i++)y[i]=x[i]*s.c[i]%P;if(ext)for(int j=m;j<n;j++)y[j]=x[j]*c%P;return y;};
  V pw(n,0);for(int i=0;i<m;i++)pw[i]=s.e[i];if(ext)pw[2*m]=1;pw=opC(pw); // C eta
  vector<M>F(kmax+1);M cur;
  for(int k=2;k<=kmax;k++){M nx=cur;for(auto&x:cur){nx.push_back(opA(x));nx.push_back(opC(x));}V a=opA(pw);pw=opC(pw);V d(n);for(int i=0;i<n;i++)d[i]=md((long)k*a[i]-pw[i]);nx.push_back(d);rref(nx,n);cur=nx;F[k]=cur;}
  return F;}
// solutions (a,h) of order >= k for node c; F from Fspaces(s,k,true,c)
M sol(const Op&s,const M&F,int c){int m=s.m,n=m+1+m-1;M E;V e0(n,0);for(int j=0;j<m;j++)e0[j]=s.e[j];e0[m]=md(-c);E.push_back(e0);
  for(auto&x:F){V e(n,0);for(int j=0;j<=m;j++)e[j]=x[m+j];for(int j=1;j<m;j++)e[m+j]=x[j];E.push_back(e);}
  M S=null(E,n),o;for(auto&v:S){V w(v.begin(),v.begin()+m+1);o.push_back(w);}return o;}
M copies(const Op&s,int c){M T;for(int q=0;q<s.m;q++)if(s.c[q]==c){V w(s.m+1,0);for(int j=0;j<s.m;j++)w[j]=s.A[q][j];w[s.m]=s.e[q];T.push_back(w);}rref(T,s.m+1);return T;}
int need(const Op&s){int k=1;for(int j=1;j<=9;j++){int ct=0;for(int i=1;i<s.m;i++)ct+=s.o[i]<j;if(ct==D[j])k=j;}return k;}
Op add(const Op&s,int c,const V&z,int ord){Op t=s;t.m++;t.c.push_back(c);t.e.push_back(z[s.m]);t.o.push_back(ord);for(auto&r:t.A)r.push_back(0);V a(z.begin(),z.begin()+s.m);a.push_back(0);t.A.push_back(a);return t;}
bool inspan(const M&T,const V&v,int n){M A=T;int r=rref(A,n);A.push_back(v);return rref(A,n)==r;}
struct Ch{int c;V z;int ord;};
long sampled=0;
vector<Ch> children(const Op&s,int kmin,const vector<int>&nodes){vector<Ch>out;int n=s.m+1;
  for(int c:nodes){auto F=Fspaces(s,KM,true,c);M T=copies(s,c);M S=kmin>=2?sol(s,F[kmin],c):sol(s,M(),c);
    M Q;M U=T;for(auto&v:S)if(!inspan(U,v,n)){Q.push_back(v);U.push_back(v);}
    if(Q.empty())continue;vector<V>cl;int e=Q.size();auto comb=[&](const V&f){V v(n,0);for(int a=0;a<e;a++)for(int j=0;j<n;j++)v[j]=(v[j]+f[a]*Q[a][j])%P;bool nz=false;for(int x:f)nz|=x;if(nz)cl.push_back(v);};
    if(e==1)comb({1});else{sampled++;for(int u=0;u<(e==2?P+1:P);u++){if(e==2){comb(u<P?V{1,u}:V{0,1});}else{V f(e);for(int&x:f)x=rng()%P;comb(f);}}}
    vector<M>hi;for(int k=kmin+1;k<=KM;k++){if(k<2){hi.push_back(S);continue;}M X=sol(s,F[k],c);for(auto&t:T)X.push_back(t);rref(X,n);hi.push_back(X);}
    for(auto&v:cl){int o=kmin;for(int k=kmin+1;k<=KM;k++){if(!inspan(hi[k-kmin-1],v,n))break;o=k;}out.push_back({c,v,o});}}
  return out;}
// dim of K_k(m): rows on 2..m orthogonal to F_k that act as 0 on V_k; rows on stages 1..m0 only
int dimK(const Op&s,const vector<M>&F,int k,int m0,int*U=0){M E;for(auto&x:F[k]){V e(x.begin()+1,x.begin()+m0);E.push_back(e);}M R=null(E,m0-1);M Ac;for(auto&r:R){V a(k);for(int j=1;j<=k;j++){long z=0;for(int i=1;i<m0;i++){long p=r[i-1]*s.e[i]%P;for(int q=0;q<j;q++)p=p*s.c[i]%P;z+=p;}a[j-1]=z%P;}Ac.push_back(a);}int d=R.size(),r=rref(Ac,k);if(U)*U=k-r;return d-r;}
map<string,long> cnt; void C(const string&s){cnt[s]++;}
int main(int ac,char**av){P=atoi(av[1]);rng.seed(atoi(av[2]));double SEC=atof(av[3]);int KF=ac>4?atoi(av[4]):-1;bool GA=getenv("GAMMA");clock_t t0=clock();auto el=[&](){return (clock()-t0)/(double)CLOCKS_PER_SEC;};
  for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)iv[i]=j; vector<int>all;for(int i=0;i<P;i++)all.push_back(i);
  while(el()<SEC){Op s;s.m=1;s.c={0};s.e={1};s.o={0};s.A={{0}};bool ok=true;
    static const int want[]={0,0,1,2,3,4,4,5,5};           // orders of the stages 2..8
    while(s.m<8&&ok){int st=s.m+1,k=need(s);vector<int>nd={(int)(rng()%P)};if(st==4||st==5)nd={1};if(KF>=0&&(st==6||st==7))nd={KF};
      auto ch=children(s,k,nd);vector<Ch>g;for(auto&x:ch)if(x.ord==want[st])g.push_back(x);if(g.empty()){ static int tries=0; if(++tries%60==0)ok=false; continue;}
      auto&x=g[rng()%g.size()];s=add(s,x.c,x.z,x.ord);}
    if(!ok)continue; {auto F=Fspaces(s,4,false,0);int k4=dimK(s,F,4,8);if(GA&&!k4)continue;C(k4?"1 openings with 8 stages, gamma":"1 openings with 8 stages, alpha or beta");}
    double lim=min(SEC,el()+ (getenv("SLICE")?atof(getenv("SLICE")):SEC/8));
    // depth-first search
    vector<Op>stk={s};
    while(!stk.empty()&&el()<lim){Op q=stk.back();stk.pop_back();int m=q.m;
      auto F=Fspaces(q,9,false,0);auto K=[&](int k,int mm,int*U=0){return dimK(q,F,k,mm,U);};string os;for(int i=8;i<m;i++)os+=(char)('0'+min(q.o[i],9));
      bool ga=K(4,8)>0; bool two=q.c[5]==q.c[6]; bool g0=m>=9&&K(5,9)>0; string pre=string(two?"II ":"I  ")+(ga?(g0?"gamma, K_5(9) != 0;":"gamma, K_5(9)  = 0;"):"alpha or beta;     ");
      // e1: some row of R_7(m) acts on V_7 as a nonzero multiple of e_1 (kills t^2..t^7), or as 0
      auto e1=[&](int mm){int U;M E;for(auto&x:F[7]){V e(x.begin()+1,x.begin()+mm);E.push_back(e);}M R=null(E,mm-1);M Ac;for(auto&r:R){V a(6);for(int j=2;j<=7;j++){long z=0;for(int i=1;i<mm;i++){long p=r[i-1]*q.e[i]%P;for(int u=0;u<j;u++)p=p*q.c[i]%P;z+=p;}a[j-2]=z%P;}Ac.push_back(a);}int d=R.size();return d>rref(Ac,6);};
      if(m>=9){if(m<=13)C("2 "+pre+" orders from stage 9: "+os+(g0&&!two&&m>=10&&os.find('6',1)==string::npos?(e1(m)?"   (e_1 row)":"   (no e_1 row)"):""));
       if(m==12&&g0&&ga&&q.o[9]>=7&&q.o[10]>=7&&q.o[11]>=7)C(string("G ")+(two?"II":"I ")+" K_5(9) != 0, stages 10, 11, 12 of order >= 7"+(two?" VIOLATION":e1(12)?" with an e_1 row (case O1)":" without e_1 row VIOLATION"));
       if(m==12&&g0&&ga&&q.o[9]==7&&q.o[10]==7&&q.o[11]==6)C(string("H ")+(two?"II":"I ")+" K_5(9) != 0, orders 6,7,7,6"+(e1(11)?", e_1 row":", no e_1 row")+(K(6,12)?", K_6(12) != 0":", K_6(12) = 0"));
       if(m==10&&g0&&ga&&two&&q.o[9]==7){int u9,u;K(5,9,&u9);K(5,10,&u);C(string("I II K_5(9) != 0, stage 10 of order 7, r_10(q) ")+(u==u9?"= 0 VIOLATION":"!= 0"));}
       // claims
       if(m==10&&K(5,9)==0&&q.o[9]>=7){C(string("A stage 10 of order 7, K_5(9) = 0: ")+(ga?"gamma":"alpha/beta VIOLATION")+(q.c[8]==q.c[9]?"":" c_9 != c_10 VIOLATION"));}
       if(m==11&&K(5,10)==0&&K(5,9)==0&&q.o[9]==7&&q.o[10]>=7)C("B stage 10 of order 7, K_5(10) = 0, stage 11 of order >= 7 VIOLATION");
       if(m==12&&q.o[9]==6&&q.o[8]==6){bool k0=K(5,10)==0;C(string("C orders 6,6,7, stage 12 of order ")+(q.o[11]>=8?">= 8":"7")+(k0?", K_5(10) = 0":", K_5(10) != 0")+(k0&&q.o[11]>=8?" VIOLATION":""));}
       auto ex=[&](int k,int mm){int ct=0;for(int i=1;i<mm;i++)ct+=q.o[i]<k;return ct==D[k];};
       if(m>=14&&ex(7,12)&&ex(8,12)){bool k6=K(6,12)==0;
        if(m==14)C(string("D F_7, F_8 exhausted at 12, orders of 13, 14: ")+(char)('0'+min(q.o[12],9))+","+(char)('0'+min(q.o[13],9))+(k6?"  K_6(12) = 0":"  K_6(12) != 0")+(k6&&(q.o[12]!=8||q.o[13]!=8)?" VIOLATION":""));
        if(m==15&&q.o[13]==8)C(string("E stage 15 of order >= 9:")+(k6?" K_6(12) = 0":" K_6(12) != 0")+(K(6,13)?", K_6(13) != 0":", K_6(13) = 0")+(K(7,15)?", K_7(15) != 0":", K_7(15) = 0"));
        if(m==16&&q.o[13]==8){bool h=K(6,13)==0&&K(7,15)==0;C(string("F stages 15 and 16 of order >= 9: K_6(13) = ")+to_string(K(6,13))+", K_7(15) = "+to_string(K(7,15))+(h?" VIOLATION":""));}}
      }
      if(m>=16)continue;
      auto ch=children(q,need(q),all);shuffle(ch.begin(),ch.end(),rng);
      // keep at most 12 children of each order, high orders explored first
      map<int,int>seen;vector<Op>nx;for(auto&x:ch){if(seen[x.ord]++>=12)continue;int ct=0;bool bad=false;Op t=add(q,x.c,x.z,x.ord);for(int j=1;j<=9;j++){ct=0;for(int i=1;i<t.m;i++)ct+=t.o[i]<j;bad|=ct>D[j];}if(!bad)nx.push_back(t);}
      stable_sort(nx.begin(),nx.end(),[](const Op&a,const Op&b){return a.o.back()<b.o.back();});for(auto&t:nx)stk.push_back(t);
    }}
  printf("P=%d seed %s%s%s  (%ld node/opening pairs with more than one free parameter)\n",P,av[2],KF>=0?" c_6 = c_7 = ":"",KF>=0?av[4]:"",sampled);for(auto&x:cnt)if(x.first[0]!='2')printf("  %8ld  %s\n",x.second,x.first.c_str());
  map<string,long>o2;for(auto&x:cnt)if(x.first[0]=='2')printf("  %8ld  %s\n",x.second,x.first.c_str()+2);
}
