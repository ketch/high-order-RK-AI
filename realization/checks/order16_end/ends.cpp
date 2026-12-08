// ends.cpp   P SEED SECONDS [DUMPFILE]
// Openings of explicit methods modulo a prime P, built stage by stage from the definitions (own code; no formulas for states).
// "Stage m has order k": some row r on the stages 2..m with r_m != 0 is orthogonal to F_k, i.e. m is not a pivot of F_k.
// Given the first m-1 stages and the node x of stage m, all pairs (r, l = rA) are the solutions of a linear system:
//   r(C-x) in R_(k-1)(m-1),  l in R_(k-1)(m-1),  (i+1) l c^i = r c^(i+1)  (i = 1..k-1);   row m of A follows from l = rA.
// The conclusion c_4 = c_5 != 0 of lem:opening (it uses the order conditions) is imposed.
// Environment GAMMA=1: only states gamma are continued after stage 9; otherwise only alpha and beta.
// Random openings with the orders 1,2,3,4,4,5,5,6 at the stages 2..9; then ALL stages 10, 11, 12 of orders 6, 7, 7,
// then ALL stages 13 and 14 of order 8 (type A: only for the first 30 twelve-stage openings over each nine stages, as a control;
// type B: for all of them. The last opening may be cut off by the time limit.) (A solution space with more than one free parameter is sampled; this is counted.)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
#include <random>
#include <chrono>
#include <algorithm>
using namespace std; typedef vector<int> V; typedef vector<V> M;
int P; int INV[2000]; mt19937 rng; long sampled=0;
inline int md(long a){a%=P; return a<0?a+P:a;}
int rref(M&A,int n,V&piv){ int r=0; piv.clear();
  for(int c=0;c<n&&r<(int)A.size();c++){ int i=r; while(i<(int)A.size()&&!A[i][c]) i++; if(i==(int)A.size()) continue; swap(A[i],A[r]);
    int k=INV[A[r][c]]; for(int j=c;j<n;j++) A[r][j]=A[r][j]*k%P;
    for(int s=0;s<(int)A.size();s++) if(s!=r&&A[s][c]){ int q=P-A[s][c]; for(int j=c;j<n;j++) A[s][j]=(A[s][j]+q*A[r][j])%P; }
    piv.push_back(c); r++; }
  A.resize(r); return r; }
int rankof(M A,int n){ V p; return A.empty()?0:rref(A,n,p); }
M null(M A,int n){ V p; if(!A.empty()) rref(A,n,p); M out; vector<char> is(n,0); for(int x:p) is[x]=1;
  for(int f=0;f<n;f++) if(!is[f]){ V v(n,0); v[f]=1; for(size_t r=0;r<p.size();r++) v[p[r]]=md(-A[r][f]); out.push_back(v);} return out; }
struct Pre{ int n; V c; M A; vector<M> F; };            // n stages, index 0 = stage 1; F[k]: basis of F_k on these stages (rref: pivots = first nonzero positions)
V mulA(const Pre&p,const V&v){ V w(p.n,0); for(int i=0;i<p.n;i++){ long s=0; for(int j=0;j<i;j++) s+=p.A[i][j]*v[j]; w[i]=s%P;} return w; }
V mulC(const Pre&p,const V&v){ V w(p.n); for(int i=0;i<p.n;i++) w[i]=p.c[i]*v[i]%P; return w; }
void fill(Pre&p){ p.F.assign(9,M()); V piv;
  for(int k=2;k<=8;k++){ M B=p.F[k-1]; V x(p.n,1); for(int j=0;j<k-1;j++) x=mulC(p,x); V y=mulA(p,x),z=mulC(p,x); for(int i=0;i<p.n;i++) y[i]=md(y[i]-(long)z[i]*INV[k]);
    for(auto&v:p.F[k-1]){ B.push_back(mulA(p,v)); B.push_back(mulC(p,v)); } B.push_back(y); rref(B,p.n,piv); p.F[k]=B; } }
V pivots(const M&B){ V r; for(auto&v:B){ int i=0; while(!v[i]) i++; r.push_back(i+1);} return r; }
bool spans(const Pre&p){ M B; V piv; V o(p.n,1); B.push_back(mulC(p,o)); int r=1; rref(B,p.n,piv);
  while(1){ M D=B; for(auto&v:B){ D.push_back(mulA(p,v)); D.push_back(mulC(p,v)); } rref(D,p.n,piv); if((int)D.size()==(int)B.size()) break; B=D; } return (int)B.size()==p.n-1; }
// all rows of A for a new stage with node x and order k
M extend0(const Pre&p,int k,int x){ int m=p.n+1,a=m-1,b=m-2,n=a+b; M E; M out;         // unknowns r_2..r_m, l_2..l_(m-1)
  for(auto&y:p.F[k-1]){ V e(n,0),g(n,0); for(int i=0;i<b;i++){ e[i]=md((long)(p.c[i+1]-x)*y[i+1]); g[a+i]=y[i+1]; } E.push_back(e); E.push_back(g); }
  for(int i=1;i<k;i++){ V e(n,0); for(int s=0;s<b;s++){ int q=1; for(int t=0;t<i;t++) q=q*p.c[s+1]%P; e[a+s]=(i+1)*q%P; e[s]=md(-(long)q*p.c[s+1]); } int q=1; for(int t=0;t<=i;t++) q=q*x%P; e[a-1]=md(-q); E.push_back(e); }
  M K=null(E,n); int j=-1; for(size_t i=0;i<K.size();i++) if(K[i][a-1]) j=i; if(j<0) return out;
  V s=K[j]; int q=INV[s[a-1]]; for(int&z:s) z=z*q%P; M D; 
  auto row=[&](const V&v){ V w(b,0); for(int t=0;t<b;t++){ long z=v[a+t]; for(int i=t+1;i<b;i++) z-=v[i]*p.A[i+1][t+1]; w[t]=md(z);} return w; };
  for(int i=0;i<(int)K.size();i++) if(i!=j){ V v=K[i]; int f=v[a-1]; for(int t=0;t<n;t++) v[t]=md(v[t]-(long)f*s[t]); D.push_back(row(v)); }
  V base=row(s),pv; if(b&&!D.empty()) rref(D,b,pv); else D.clear();
  auto put=[&](const V&w){ V z(m,0); long t=0; for(int i=0;i<b;i++){ z[i+1]=w[i]; t+=w[i]; } z[0]=md(x-t); out.push_back(z); };
  // Stages i with c_i = x (stage 1 if x = 0): the row of stage i itself is a solution (a copy, not allowed), and replacing stage m by
  // a combination of m and i is a change of basis that commutes with C. So only the classes modulo copies and scaling are needed.
  M I; for(int i=0;i<p.n;i++) if(p.c[i]==x){ V w(b,0); for(int t=0;t<b;t++) w[t]=t+1<i?p.A[i][t+1]:0; I.push_back(w); }
  if(I.empty()){ if(D.empty()) put(base);
    else if(D.size()==1) for(int u=0;u<P;u++){ V w=base; for(int i=0;i<b;i++) w[i]=(w[i]+u*D[0][i])%P; put(w); }
    else { sampled++; for(int u=0;u<P;u++){ V w=base; for(auto&d:D){ int f=rng()%P; for(int i=0;i<b;i++) w[i]=(w[i]+f*d[i])%P; } put(w); } } return out; }
  M S; for(size_t i=1;i<I.size();i++){ V w(b); for(int t=0;t<b;t++) w[t]=md(I[i][t]-I[0][t]); S.push_back(w); }
  int rs=rankof(S,b); M Q; for(auto&d:D){ M T=S; T.push_back(d); int r=rankof(T,b); if(r>rs){ S=T; rs=r; Q.push_back(d); } }
  auto pq=[&](const V&f){ V w=I[0]; for(size_t e=0;e<Q.size();e++) for(int i=0;i<b;i++) w[i]=(w[i]+f[e]*Q[e][i])%P; put(w); };
  if(Q.size()==1) pq(V{1}); else if(Q.size()==2){ pq(V{0,1}); for(int u=0;u<P;u++) pq(V{1,u}); }
  else if(Q.size()>2){ sampled++; for(int u=0;u<P;u++){ V f(Q.size()); for(int&z:f) z=rng()%P; pq(f); } }
  return out; }
Pre add(const Pre&p,int x,const V&row){ Pre q; q.n=p.n+1; q.c=p.c; q.c.push_back(x); q.A=p.A; q.A.push_back(row); fill(q); return q; }
M extend(const Pre&p,int k,int x){ M L=extend0(p,k,x),o; for(auto&a:L){ Pre q=add(p,x,a); if(!spans(q)) continue;
  for(int y:pivots(q.F[k])) if(y==q.n){ printf("ERROR: stage %d is a pivot of F_%d\n",q.n,k); exit(1); } o.push_back(a); } return o; }
bool ext(const Pre&p,int k,int x){ for(auto&a:extend(p,k,x)) if(spans(add(p,x,a))) return true; return false; }
M R(const Pre&p,int k,int m){ M E; for(auto&y:p.F[k]) E.push_back(V(y.begin()+1,y.begin()+m)); return null(E,m-1); }       // rows on 2..m
M act(const Pre&p,const M&rows,int d){ M o; for(auto&r:rows){ V v(d,0); for(int j=1;j<=d;j++){ long s=0; for(size_t i=0;i<r.size();i++){ int q=1; for(int t=0;t<j;t++) q=q*p.c[i+1]%P; s+=r[i]*q; } v[j-1]=s%P; } o.push_back(v);} return o; }
M U(const Pre&p,int k,int m){ return null(act(p,R(p,k,m),k),k); }
int dimQ(const M&u,int d){ M B; for(auto f:u){ V a=f; a.push_back(0); V t(1,0),J(1,0); for(int i=0;i<d;i++){ t.push_back(f[i]); J.push_back(f[i]*INV[i+2]%P);} B.push_back(a); B.push_back(t); B.push_back(J);} return rankof(B,d+1); }
void dump(FILE*f,const Pre&p,const string&s){ if(!f) return; fprintf(f,"# %s\nP %d n %d\n",s.c_str(),P,p.n); for(int i=0;i<p.n;i++){ for(int j=0;j<i;j++) fprintf(f,"%d ",p.A[i][j]); fprintf(f,"\n"); } fflush(f); }
int main(int ac,char**av){ P=atoi(av[1]); rng.seed(atoi(av[2])); double T=atof(av[3]); FILE*df=ac>4?fopen(av[4],"w"):0; INV[1]=1; for(int i=2;i<P;i++) INV[i]=(long)(P-P/i)*INV[P%i]%P;
  auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  map<string,long> cnt; map<string,int> dumped; int ord[]={0,0,1,2,3,4,4,5,5,6}; long nine=0;
  while(el()<T){ Pre p; p.n=1; p.c={0}; p.A={V()}; fill(p); bool ok=true;
    { int x=1+rng()%(P-1); p=add(p,x,V{x}); }
    for(int m=3;m<=9&&ok;m++){ vector<pair<int,V>> ch; V xs(P); for(int i=0;i<P;i++) xs[i]=i; shuffle(xs.begin(),xs.end(),rng); ok=false; if((m==7||m==9)&&rng()%4) swap(xs[0],*find(xs.begin(),xs.end(),p.c[m-2]));   // prefer c_7 = c_6 (opening II) and c_9 = c_8 (beta)
     
      for(int x:xs){ if(m==5&&(x!=p.c[3]||!x)) continue; M L=extend(p,ord[m],x); if(L.empty()) continue; Pre q=add(p,x,L[rng()%L.size()]); if(!spans(q)) continue; if(m>=6&&m<=9&&(int)q.F[5].size()!=5) continue;
        if(m==5&&q.F[4].size()!=3) continue; p=q; ok=true; break; } }
    if(!ok) continue; if(p.F[5].size()!=5||p.F[6].size()!=7) { cnt["nine stages with other dimensions"]++; continue; } nine++;
    int s4=rankof(act(p,R(p,4,8),4),4); string st=p.c[5]==p.c[6]?"II ":"I "; M r7=R(p,5,7),rho=R(p,6,9);
    if(p.c[3]!=p.c[4]||!p.c[3]) st="(c4 != c5 or 0) "+st;
    if(s4<4) st+="gamma"; else { V l(8,0); for(int t=0;t<8;t++){ long z=0; for(int i=0;i<8;i++) z+=(i+1<9&&t+1<i+1)?rho[0][i]*p.A[i+1][t+1]:0; l[t]=z%P; } V a=r7[0]; a.resize(8,0); bool al=rankof(M{a,l},8)==1; st+=al?"alpha":"beta"; if(!al&&p.c[7]!=p.c[8]) st+=" WRONG(c8 != c9)"; }
    cnt["1 nine stages: "+st]++; if(s4==4){ if(U(p,5,9).size()!=2) cnt["WRONG dim U_5(9)"]++; if(pivots(p.F[6])!=V{2,3,4,5,6,7,8}) cnt["WRONG Piv F_6"]++; }
    for(int x=0;x<P;x++) if(ext(p,7,x)) cnt["2 stage 10 of order 7: "+st]++;
    if((s4<4)!=(getenv("GAMMA")!=0)) continue; int na=0; for(int x10=0;x10<P;x10++) for(auto&a10:extend(p,6,x10)){ Pre q=add(p,x10,a10); if(!spans(q)||q.F[7].size()!=9) continue;
      for(int x11=0;x11<P;x11++) for(auto&a11:extend(q,7,x11)){ if(el()>T) break; Pre u=add(q,x11,a11); if(!spans(u)) continue; int u5=U(u,5,11).size(); if(u5&&na>=30) continue;
        for(int x12=0;x12<P;x12++){ if(el()>T||(u5&&na>=30)) break; if(ext(u,8,x12)) cnt["3 stage 12 of order 8: "+st+(u5?" type A":" type B")]++;
          for(auto&a12:extend(u,7,x12)){ if(el()>T||(u5&&na>=30)) break; na+=u5>0; Pre v=add(u,x12,a12); if(!spans(v)||v.F[7].size()!=9||v.F[6].size()!=7||v.F[5].size()!=5||v.F[4].size()!=3){ cnt["not spanning or other dimensions at 12"]++; continue; }
            int dq=dimQ(U(v,6,12),6),ud=U(v,6,12).size(); string ty=st+(u5?" type A":" type B")+" dim U "+to_string(ud)+" dim(U+JU+tU) "+to_string(dq);
            if(!u5){ V n={x10,x11,x12}; sort(n.begin(),n.end()); int d=unique(n.begin(),n.end())-n.begin(); ty+=" distinct nodes "+to_string(d); }
            cnt["4 twelve stages: "+ty]++; if(dumped["4"+ty]++<2) dump(df,v,"twelve stages, "+ty);
            bool h13=false,h14=false; for(int x=0;x<P;x++) for(auto&a13:extend(v,8,x)){ Pre w=add(v,x,a13); if(!spans(w)) continue; h13=true; int f6=rankof(act(w,R(w,6,13),6),6)==(int)R(w,6,13).size();
                if(!u5){ int ww=x10==x11?x12:x10==x12?x11:x10; if(x!=ww) cnt["WRONG c_13 != w: "+ty]++; if(!f6) cnt["5a R_6(13) not faithful: "+ty]++; }
                if(dumped["5"+ty]++<2) dump(df,w,"thirteen stages, stage 13 of order 8, "+ty);
                for(int y=0;y<P&&!h14;y++) for(auto&a14:extend(w,8,y)){ Pre z=add(w,y,a14); if(!spans(z)) continue; h14=true; if(dumped["6"+ty]++<2) dump(df,z,"fourteen stages, stages 13, 14 of order 8, dim F_8 = "+to_string(z.F[8].size())+", "+ty); break; } }
            if(h13) cnt["5 with a stage 13 of order 8: "+ty]++; if(h14) cnt["6 with stages 13, 14 of order 8 (dim F_8 = 11 on 14 stages): "+ty]++; } } } } }
  printf("P = %d, seed %s: %ld openings with nine stages, %.0f s, %ld solution spaces sampled\n",P,av[2],nine,el(),sampled); for(auto&x:cnt) printf("  %8ld  %s\n",x.second,x.first.c_str()); }
