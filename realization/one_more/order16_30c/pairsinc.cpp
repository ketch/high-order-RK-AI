// pairsinc q Q OUT SPEC..: as ../order16_30/pairs30.cpp, but two ends fit iff U(right) is contained in P(left) and U(left) in P(right)
// (inclusion instead of equality, for ends with a spare dimension, class I' of ../order16_30/NOTES.md).  SPEC = LABEL:ALLC:FILE as in pairs30.
// Pairs with dim P(right) = 2 are found by hashing (then U(left) = P(right) is forced if dim U(left) = 2); pairs with dim P(right) >= 3 by brute force.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <unordered_map>
#include <map>
#include <fstream>
#include <sstream>
using namespace std; typedef long long ll; typedef vector<vector<int>> Mat; static int q,Q; static vector<int> inv_;
static int md(ll a){a%=q;return a<0?a+q:a;}
static int rref(Mat&M,int nc,vector<int>&piv){int r=0;piv.clear();for(int c=0;c<nc&&r<(int)M.size();c++){int p=-1;for(int i=r;i<(int)M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);int iv=inv_[M[r][c]];for(auto&v:M[r])v=(ll)v*iv%q;for(int i=0;i<(int)M.size();i++)if(i!=r&&M[i][c]){int f=q-M[i][c];for(size_t k=0;k<M[i].size();k++)M[i][k]=(M[i][k]+(ll)f*M[r][k])%q;}piv.push_back(c);r++;}M.resize(r);return r;}
static Mat nullsp(Mat E,int nv){vector<int>piv;rref(E,nv,piv);Mat N;vector<char>is(nv,0);for(int c:piv)is[c]=1;for(int f=0;f<nv;f++)if(!is[f]){vector<int>v(nv,0);v[f]=1;for(size_t i=0;i<piv.size();i++)v[piv[i]]=md(-E[i][f]);N.push_back(v);}return N;}
static string key(Mat M,int n){vector<int>p;rref(M,n,p);string k;k.push_back((char)M.size());for(auto&v:M)for(int a:v){k.push_back((char)(a&255));k.push_back((char)(a>>8));}return k;}
static bool incl(const Mat&U,const Mat&P,int n){ Mat M=P; vector<int>p; int r=rref(M,n,p); for(auto&u:U) M.push_back(u); return rref(M,n,p)==r; }   // U contained in P
struct Pt{int spec,c,line;Mat U,P;string kU,kP;};
int main(int ac,char**av){q=atoi(av[1]);Q=atoi(av[2]);inv_.assign(q,0);inv_[1]=1;for(int i=2;i<q;i++)inv_[i]=(ll)(q-q/i)*inv_[q%i]%q;vector<ll>f(2*Q+2,1);for(int i=1;i<2*Q+2;i++)f[i]=f[i-1]*i%q;vector<vector<int>>G(Q+1,vector<int>(Q+1));for(int i=1;i<=Q;i++)for(int j=1;j<=Q;j++)G[i][j]=f[i]*f[j]%q*inv_[f[i+j+1]]%q;
 vector<Pt>T;vector<string>lab;vector<vector<string>>path;FILE*out=fopen(av[3],"w");
 for(int a=4;a<ac;a++){string s=av[a];size_t i=s.find(':'),j=s.find(':',i+1);lab.push_back(s.substr(0,i));bool all=s[i+1]=='1';ifstream in(s.substr(j+1));string l;int ln=0;map<pair<int,int>,ll>cnt;path.push_back({});
  while(getline(in,l)){vector<string>p;stringstream ss(l);string t;while(getline(ss,t,'|'))p.push_back(t);path.back().push_back(p[0]);Mat M[2];for(int h=0;h<2;h++){int k=Q-h;stringstream u(p[1+h]);int nr,r;u>>nr>>r;for(int x=0;x<r;x++){vector<int>v(k);for(int&z:v)u>>z;M[h].push_back(v);}}vector<int>C;if(all)for(int c=1;c<q;c++)C.push_back(c);else{stringstream u(p[4]);string w;u>>w;int c;while(u>>c)C.push_back(c);}
   for(int c:C){Mat A=M[0],B=M[1];for(Mat*X:{&A,&B})for(auto&v:*X){ll pw=1;for(int&z:v){pw=pw*c%q;z=z*pw%q;}}Mat U=nullsp(B,Q-1),U8=nullsp(A,Q);Mat E;for(auto&u:U8){vector<int>e(Q-1);for(int i=1;i<Q;i++){ll x=0;for(int j=1;j<=Q;j++)x+=(ll)G[i][j]*u[j-1];e[i-1]=x%q;}E.push_back(e);}Mat P=nullsp(E,Q-1);cnt[{(int)U.size(),(int)P.size()}]++;T.push_back({a-4,c,ln,U,P,key(U,Q-1),key(P,Q-1)});}ln++;}
  printf("q %d %s lines %d points:",q,lab.back().c_str(),ln);for(auto&e:cnt)printf(" (dimU %d,dimP %d):%lld",e.first.first,e.first.second,e.second);printf("\n");fflush(stdout);}
 unordered_map<string,vector<int>>HP;vector<int>big;for(int i=0;i<(int)T.size();i++){if(T[i].P.size()==2)HP[T[i].kP].push_back(i);else if(T[i].P.size()>2)big.push_back(i);}
 map<pair<int,int>,ll>one,two; auto test=[&](int l,int r){ // l left, r right: U(r) in P(l) and U(l) in P(r)
   one[{T[l].spec,T[r].spec}]++; if(incl(T[r].U,T[l].P,Q-1)&&incl(T[l].U,T[r].P,Q-1)){two[{T[l].spec,T[r].spec}]++;fprintf(out,"%s c %d %s ||| %s c %d %s\n",lab[T[l].spec].c_str(),T[l].c,path[T[l].spec][T[l].line].c_str(),lab[T[r].spec].c_str(),T[r].c,path[T[r].spec][T[r].line].c_str());} };
 for(int l=0;l<(int)T.size();l++){ if(T[l].U.size()==2){auto it=HP.find(T[l].kU);if(it!=HP.end())for(int r:it->second)test(l,r);} for(int r:big) if(incl(T[l].U,T[r].P,Q-1)) test(l,r); }
 for(auto&e:one)printf("q %d %s-%s candidates %lld full %lld\n",q,lab[e.first.first].c_str(),lab[e.first.second].c_str(),e.second,two.count(e.first)?two[e.first]:0);printf("q %d DONE\n",q);}
