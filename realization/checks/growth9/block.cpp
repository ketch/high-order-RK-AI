// block.cpp  Exhaustive search for a counterexample to Proposition 4 (the ladder) on a block of stages over F_P.
// Usage: block P r [drop]      r = number of stages before b1 ("pre"); stages b1..b6 follow.
// Rows: psi, chi (b1,b2), g1, g2 (b3,b4), f1, f2 (b5,b6), explicit vectors, C = diag(c), A strictly lower triangular.
// Conditions, as in the proof:  g1A, g1(C-y1) in M = <psi,chi>;  g2A, g2(C-y2) in <M,g1>;  f1A, f1(C-x) in G = <g1,g2>;
//   f2A, f2(C-x') in <G,f1>;  g1Z = g2Z = f1Z = f2Z = 0, Z = A^2-CA+AC;
//   (inj) A injective on <psi,chi,g1>, on <g1,g2,f1> and on <f1,f2>;  (E) C is not a scalar on G, nor on <f1,f2>.
// Only legitimate normalizations are used: chi mod psi, g2 mod g1, f2 mod f1, and C -> C+const (c_b1 = 0).
// A is determined on the rows by the prescribed images; psiA = X1 (on pre), chiA = X2 (on pre, b1) are unknowns.
// The configurations (nodes of pre, b1..b4; psi, chi) are visited in random order until SEC (4th argument) is over; an inner loop is never cut.
// INTER=1 (environment): the stages have the orders k, k+1, k, k+1, that is, they carry psi, g1, chi, g2 (chi is normalized mod psi, g1).
// drop: none | Eg | Ef | injM | injG | injf | Zg1 | Zg2 | Zf1 | Zf2 | diagf (f1(C-x) may be nonzero at x-nodes)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <ctime>
#include <random>
#include <algorithm>
using namespace std;
struct V{signed char a[10];V(int n=0,int v=0){memset(a,v,sizeof a);}signed char&operator[](int i){return a[i];}int operator[](int i)const{return a[i];}}; int P,r,N; string drop="none"; int inv_[64];
static inline int md(int a){a%=P;return a<0?a+P:a;}
int rankv(vector<V> M){int rk=0;for(int c=0;c<N&&rk<(int)M.size();c++){int p=-1;for(int i=rk;i<(int)M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[rk]);int q=inv_[M[rk][c]];for(int i=rk+1;i<(int)M.size();i++)if(M[i][c]){int f=md(M[i][c]*q);for(int j=0;j<N;j++)M[i][j]=md(M[i][j]-f*M[rk][j]);}rk++;}return rk;}
V lin(int a,const V&x,int b,const V&y){V z(N);for(int i=0;i<N;i++)z[i]=md(a*x[i]+b*y[i]);return z;}
V shiftC(const V&x,const V&c,int y){V z(N);for(int i=0;i<N;i++)z[i]=md(x[i]*(c[i]-y));return z;}
bool zero(const V&x){for(int i=0;i<N;i++)if(x.a[i])return false;return true;}
// all rows f ending at stage e (entry 1) with f(C-c_e) = s; norm: stage whose entry is normalized to 0 (or -1)
void rowsWith(const V&s,const V&c,int e,int norm,bool nodiag,vector<V>&out){
  out.clear();V f(N,0);f[e]=1;vector<int>fr;for(int j=e;j<N;j++)if(s[j])return;
  for(int j=0;j<e;j++){int d=md(c[j]-c[e]);if(d)f[j]=md(s[j]*inv_[d]);else{if(s[j]&&!nodiag)return;if(j!=norm)fr.push_back(j);}}
  if(norm>=0&&f[norm])return;
  long tot=1;for(size_t i=0;i<fr.size();i++)tot*=P;
  for(long q=0;q<tot;q++){long z=q;for(int j:fr){f[j]=z%P;z/=P;}out.push_back(f);}
}
int main(int ac,char**av){
  P=atoi(av[1]);r=atoi(av[2]);if(ac>3)drop=av[3];N=r+6;for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv_[i]=j;
  bool dEg=drop=="Eg",dEf=drop=="Ef",dM=drop=="injM",dG=drop=="injG",df=drop=="injf",z1=drop=="Zg1",z2=drop=="Zg2",z3=drop=="Zf1",z4=drop=="Zf2",nd=drop=="diagf";
  bool il=getenv("INTER"); int b1=r,b2=il?r+2:r+1,b3=il?r+1:r+2,b4=r+3,b5=r+4,b6=r+5; /* INTER=1: stages in the order psi, g1, chi, g2 */ long n1=0,n2=0,n3=0,S1=0,S2=0,s1f=0,s2f=0; vector<int> ex; clock_t t0=clock(); double SEC=ac>4?atof(av[4]):50; bool full=true; long done=0,all=0;
  long nn=1;for(int i=0;i<r+3;i++)nn*=P; long pp=1;for(int i=0;i<2*r;i++)pp*=P;
  vector<pair<V,pair<V,V>>> cfg;
  for(long q=0;q<nn;q++){V c(N,0);long z=q;for(int i=0;i<r;i++){c[i]=z%P;z/=P;}for(int i=r+1;i<=b4;i++){c[i]=z%P;z/=P;}
   bool so=true;for(int i=0;i+1<r;i++)if(c[i]>c[i+1])so=false;int fn=0;for(int i=0;i<N&&!fn;i++)fn=c[i];if(!so||fn>1)continue;   // C -> const*C
   for(long u=0;u<pp;u++){V psi(N,0),chi(N,0);long v=u;for(int i=0;i<r;i++){psi[i]=v%P;v/=P;}for(int i=0;i<r;i++){chi[i]=v%P;v/=P;}psi[b1]=1;chi[b2]=1;
    bool nm=true;for(int i=0;i<r;i++){int f=psi[i]?psi[i]:chi[i];if(f>1)nm=false;}if(!nm)continue;                              // scaling of a pre stage
    cfg.push_back({c,{psi,chi}});}}
  mt19937 rng(1);shuffle(cfg.begin(),cfg.end(),rng);all=cfg.size();
  for(auto&cf:cfg){{ V c=cf.first,psi=cf.second.first,chi=cf.second.second; if((clock()-t0)/(double)CLOCKS_PER_SEC>SEC){full=false;goto end;} done++;
   int y1=c[b3],y2=c[b4];
   for(int m1=0;m1<(il?P:P*P);m1++){V mm=lin(m1%P,psi,m1/P,chi);vector<V>G1;rowsWith(mm,c,b3,-1,false,G1);
   for(int l1=1;l1<(il?P:P*P);l1++){int la=l1%P,lb=l1/P;V L1=lin(la,psi,lb,chi);V W1=shiftC(L1,c,y1);if(W1[b2]&&!z1)continue; // g1Z: (la-m1a)X1+(lb-m1b)X2 = -W1
    int u1=md(la-m1%P),v1=md(lb-m1/P);
    for(auto&g1:G1){
    for(int m2=0;m2<P*P;m2++){V ms=lin(m2%P,psi,m2/P,chi);vector<V>G2;rowsWith(ms,c,b4,b3,false,G2);if(G2.empty())continue;
     if(!dEg&&y1==y2&&m1==0&&m2==0)continue;
     for(int l2=0;l2<P*P;l2++)for(int al=0;al<P;al++){ if(!l2&&!al&&!dG)continue;
      V L2=lin(l2%P,psi,l2/P,chi);V T=lin(1,L2,al,g1);V W2=lin(1,shiftC(T,c,y2),al,L1); int u2=md(l2%P-m2%P),v2=md(l2/P-m2/P); // u2 X1+v2 X2 = -W2
      if(!z2&&((W2[b3]&&!il)||W2[b2]))continue;
      // solve for X1 (pre), X2 (pre, b1)
      vector<V> X1s(1,V(N,0)),X2s(1,V(N,0)); bool ok=true;
      for(int j=0;j<b2&&ok;j++){vector<V>A1,A2;for(int a=0;a<(j<b1?P:1);a++)for(int b=0;b<P;b++){ if(!z1&&md(u1*a+v1*b+W1[j]))continue; if(!z2&&md(u2*a+v2*b+W2[j]))continue;
         for(size_t i=0;i<X1s.size();i++){V p=X1s[i],x=X2s[i];p[j]=a;x[j]=b;A1.push_back(p);A2.push_back(x);}}
        X1s=A1;X2s=A2;ok=!X1s.empty();}
      if(!ok)continue; bool inj=dM;for(size_t i=0;i<X1s.size()&&!inj;i++)inj=rankv({X1s[i],X2s[i],L1})==3;
      if(!inj)continue;
      for(auto&g2:G2){ n1++;(al?S2:S1)++;
       // level 2
       for(int x=0;x<P;x++){c[b5]=x;for(int s=0;s<P*P;s++){V ss=lin(s%P,g1,s/P,g2);vector<V>F1;rowsWith(ss,c,b5,-1,nd,F1);if(F1.empty())continue;
        for(int l=0;l<P*P;l++){V L=lin(l%P,g1,l/P,g2); if(!l&&!df&&!dG)continue; if(!z3&&md((l/P)*(y2-x)))continue; /* entry of f1Z at b4 */ if(!dG&&rankv({L1,T,L})<3)continue;
         V Zf=lin(1,shiftC(L,c,x),1,lin(md(l%P-s%P),L1,md(l/P-s/P),T)); if(!z3&&!zero(Zf))continue;
         for(auto&f1:F1){ n2++;(al?s2f:s1f)++;
          for(int x2=0;x2<P;x2++){c[b6]=x2;for(int s2=0;s2<P*P;s2++){V sp=lin(s2%P,g1,s2/P,g2); // f2 normalized to 0 at b5, so there is no f1-part in f2(C-x')
            vector<V>F2;rowsWith(sp,c,b6,b5,false,F2);if(F2.empty())continue; if(!dEf&&x==x2&&!s&&!s2)continue;
            for(int l2p=0;l2p<P*P;l2p++)for(int a=0;a<P;a++){if(!z4&&md(a*(x-x2)))continue; /* entry of f2Z at b5 */ if(!z4&&md((l2p/P)*(y2-x2)+a*f1[b4]*(y2-x2)+a*(l/P)))continue; /* at b4 */ V Lp=lin(1,lin(l2p%P,g1,l2p/P,g2),a,f1); if(!df&&rankv({L,Lp})<2)continue;
             V Zq=lin(1,lin(1,shiftC(Lp,c,x2),a,L),1,lin(md(l2p%P-s2%P),L1,md(l2p/P-s2/P),T)); if(!z4&&!zero(Zq))continue;
             n3+=F2.size(); if(ex.empty()){for(int i=0;i<N;i++)ex.push_back(c[i]);ex.push_back(al);ex.push_back(a);}
            }}}}
        }}}
       c[b5]=c[b6]=0;
      }}}}}}}}
  end: printf("%sP=%d r=%d drop=%-6s  blocks b1..b4: %ld (al=0: %ld, al!=0: %ld)   with f1: %ld (%ld, %ld)   with f1 and f2: %ld",il?"INTER ":"",P,r,drop.c_str(),n1,S1,S2,n2,s1f,s2f,n3);
  printf("   [%s: %ld of %ld configurations]",full?"exhaustive":"time limit",done,all);
  if(n3){printf("   first: nodes");for(int i=0;i<N;i++)printf(" %d",ex[i]);printf(", al=%d a=%d",ex[N],ex[N+1]);}
  printf("\n");
}
