// front7.cpp P k   Second check of seven_rows.py, in the other direction, modulo P (all parameters in F_P).
// Start from F(t^j), j = 1..k+3, with F_(j+2)(1-ka/((j+1)(j+2))) = (x+X)F_(j+1) - xX F_j, j = 1..k+1 (x = 1 by scaling, X != 1, ka != 0, all F_1, F_2; if the factor is 0,
// the equation is a condition and F_(j+2) is free: all values are tried). Rows F, SF, TF, S^2F, STF, S^3F, S^2TF on V_k. If they are independent, U = their
// common kernel in V_k has dimension k-7; print the histogram of dim Q_1(U) - dim U. Claim for k = 9: never 2 (or less) with deg Q_1(U) <= k.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
using namespace std; int P,k; int inv_[512]; typedef vector<int> V; map<pair<int,int>,long> H; long indep=0,tot=0;
static int rankred(vector<V>&M,vector<int>&pv){int r=0,n=M.empty()?0:M[0].size();pv.clear();for(int c=0;c<n&&r<(int)M.size();c++){int i=r;while(i<(int)M.size()&&!M[i][c])i++;if(i==(int)M.size())continue;swap(M[i],M[r]);int f=inv_[M[r][c]];for(int&x:M[r])x=x*f%P;for(int j=0;j<(int)M.size();j++)if(j!=r&&M[j][c]){int g=P-M[j][c];for(int q=0;q<n;q++)M[j][q]=(M[j][q]+g*M[r][q])%P;}pv.push_back(c);r++;}M.resize(r);return r;}
static V S(const V&f){V g(f.size()-1,0);for(size_t j=1;j<g.size();j++)g[j]=f[j+1]*inv_[(j+1)%P]%P;return g;}
static V T(const V&f){V g(f.size()-1,0);for(size_t j=1;j<g.size();j++)g[j]=f[j+1];return g;}
static void test(const V&F){tot++;vector<V>R={F,S(F),T(F),S(S(F)),S(T(F)),S(S(S(F))),S(S(T(F)))};vector<V>M;for(auto&r:R)M.push_back(V(r.begin()+1,r.begin()+k+1));vector<int>pv;if(rankred(M,pv)<7)return;indep++;
 vector<V>Q;vector<char>ip(k,0);for(int c:pv)ip[c]=1;for(int c=0;c<k;c++)if(!ip[c]){V u(k+3,0);u[c+1]=1;for(int i=0;i<7;i++)u[pv[i]+1]=(P-M[i][c])%P;Q.push_back(u);}
 int x=Q.size();for(int i=0;i<x;i++){V a(k+3,0),b(k+3,0);for(int j=1;j<=k;j++){a[j+1]=Q[i][j];b[j+1]=Q[i][j]*inv_[(j+1)%P]%P;}Q.push_back(a);Q.push_back(b);}int deg=0;for(auto&q:Q)for(int j=1;j<=k+1;j++)if(q[j]&&j>deg)deg=j;vector<int>p2;int r=rankred(Q,p2);H[{r-x,deg}]++;}
static void rec(V&F,int j,int s,int p,int ka){if(j>k+1){test(F);return;}int fac=(1+P-ka*inv_[(j+1)*(j+2)%P]%P)%P,rhs=(s*F[j+1]+(P-p)*F[j])%P;if(fac){F[j+2]=rhs*inv_[fac]%P;rec(F,j+1,s,p,ka);}else if(!rhs)for(int v=0;v<P;v++){F[j+2]=v;rec(F,j+1,s,p,ka);}}
int main(int c,char**v){P=atoi(v[1]);k=atoi(v[2]);for(int a=1;a<P;a++)for(int b=1;b<P;b++)if(a*b%P==1)inv_[a]=b;
 for(int X=0;X<P;X++)if(X!=1)for(int ka=1;ka<P;ka++)for(int r=0;r<=P;r++){V F(k+4,0);F[1]=r<P?1:0;F[2]=r<P?r:1;rec(F,1,(1+X)%P,X,ka);if(r==P){}}
 // F_1 = F_2 = 0: the sequence starts where the factor vanishes
 for(int X=0;X<P;X++)if(X!=1)for(int ka=1;ka<P;ka++){V F(k+4,0);rec(F,1,(1+X)%P,X,ka);}
 printf("P=%d k=%d sequences %ld, seven rows independent %ld\n",P,k,tot,indep);for(auto&h:H)printf("  dim Q_1(U)-dim U = %d, deg Q_1(U) = %d: %ld\n",h.first.first,h.first.second,h.second);}
