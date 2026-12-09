// Lemma 6 of dirk/lower3, second part (r = k-3 rows, x = 3, then a down stage), in terms of entries.  Modulo P > k+3.
// usage: eight P k [MODE [LINES]]   MODE 0: standard.  LINES: at most this many W per plane are treated (0: all)
// W = U_k(s), dim 3, of the form of Lemma 3 (iii): W = U+<w>, U a plane JU = <z1,z2>, t z1' = a z1-z2, (t-1) z2' = -n(n-a) z1 (X = 1), Jw and tw in Q_1(U).
// V_k(s) = annihilator of W in T_k, r = k-3 rows; V_(k+1)(s) = annihilator of W2 = Q_1(W)+<v>, dim 6 (b = 3).
// The entry of the rows at a stage (node c, diagonal entry a) is p in T_k modulo W with (t-c)p in W2, (J-a)p in W2+S, S = span of W and the later entries.
// A complete system needs S = T_k.  Adding entries only allows more, so for given v the largest S is found by adding all solutions.
// Both b-stages are used, so r-4 of the rows are in V_(k+2)(s), dim U_(k+2)(s) = k+2-(r-4) = 9, and U_(k+2)(s) contains Q_1(W2): so dim Q_1(W2) <= 9.   (*)
// MODE w (control): without (*).
// v is not sampled: the first entry that uses v determines it.  The equations hold for all stages (also a-stages: they express rD and rA at this stage for
// r in V_(k+1)).  Conditions on W2: not in T_k (X = 0), and some element has a t-term (A injective on V_(k+1)).  MODE g (control): the entries
// that vanish on V_(k+1) may be used from the beginning; MODE n: without the condition on the t-term.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <vector>
#include <set>
#include <algorithm>
using namespace std; typedef vector<int> Ve; typedef vector<Ve> Ma;
int P,k,N; int iv[64]; inline int md(long long x){x%=P; return x<0?x+P:x;}
struct Sp{ Ma r; vector<int> p; Ve red(Ve v)const{ for(size_t i=0;i<r.size();i++){int c=v[p[i]]; if(c) for(int j=0;j<N;j++) v[j]=md(v[j]-c*r[i][j]);} return v;}
  bool add(const Ve&w){ Ve v=red(w); int q=0; while(q<N&&!v[q]) q++; if(q==N) return false; int c=iv[v[q]]; for(auto&x:v) x=x*c%P; for(auto&s:r){int d=s[q]; if(d) for(int j=0;j<N;j++) s[j]=md(s[j]-d*v[j]);} r.push_back(v); p.push_back(q); return true;}
  bool has(const Ve&v)const{Ve x=red(v); for(int y:x) if(y) return false; return true;} int dim()const{return r.size();} };
Ve J(const Ve&y){Ve r(N,0); for(int i=0;i+1<N;i++) r[i+1]=y[i]*iv[i+2]%P; return r;}
Ve T(const Ve&y){Ve r(N,0); for(int i=0;i+1<N;i++) r[i+1]=y[i]; return r;}
Ve comb(const Ve&a,int c,const Ve&b){Ve r(N); for(int i=0;i<N;i++) r[i]=md(a[i]+(long long)c*b[i]); return r;}
int kern(Ma m,int nc,Ma&K){ int r=0,nr=m.size(); vector<int> pc; for(int c=0;c<nc&&r<nr;c++){int p=-1; for(int i=r;i<nr;i++) if(m[i][c]){p=i;break;} if(p<0) continue; swap(m[p],m[r]); int q=iv[m[r][c]]; for(int j=c;j<nc;j++) m[r][j]=m[r][j]*q%P; for(int i=0;i<nr;i++) if(i!=r&&m[i][c]){int z=P-m[i][c]; for(int j=c;j<nc;j++) m[i][j]=(m[i][j]+z*m[r][j])%P;} pc.push_back(c); r++;}
  K.clear(); vector<char> is(nc,0); for(int c:pc) is[c]=1; for(int f=0;f<nc;f++) if(!is[f]){Ve v(nc,0); v[f]=1; for(int i=0;i<r;i++) v[pc[i]]=md(-m[i][f]); K.push_back(v);} return r;}
// p in T_k with L1(p) in A and L2(p) in B, L1 = t-c, L2 = J-a+mu(t-c)
Ma solve(const Sp&A,const Sp&B,int a,int c,int mu,bool first){ Ma M(2*N,Ve(k,0)); for(int j=0;j<k;j++){ Ve e(N,0); e[j]=1; Ve l1=comb(T(e),-c,e), l2=comb(comb(J(e),-a,e),mu,l1); Ve x=A.red(l1),y=B.red(l2); for(int i=0;i<N;i++){ if(first) M[i][j]=x[i]; M[N+i][j]=y[i]; } } Ma K; kern(M,k,K); for(auto&v:K) v.resize(N,0); return K; }
// largest S: for each c the p with (t-c)p in W2 are found once (divide by t-c); then (J-a)p in W2+S is tested for all a and all p in their span
int closureS(const Sp&W,const Sp&W2,Sp&S){ vector<Ma> Pc(P); int m=W2.dim();
  for(int c=0;c<P;c++){ Ve val(m); int pv=-1; for(int i=0;i<m;i++){ long long t=0; if(!c) t=W2.r[i][0]; else {int pw=1; for(int j=0;j<N;j++){pw=pw*c%P; t+=pw*W2.r[i][j];}} val[i]=t%P; if(val[i]) pv=i; } Sp L=W;
    for(int i=0;i<m;i++){ if(i==pv) continue; Ve e=W2.r[i]; if(val[i]) e=comb(e,md(-val[i]*iv[val[pv]]),W2.r[pv]); Ve y(N,0); int car=0; for(int j=N-1;j>=1;j--){car=(e[j]+c*car)%P; y[j-1]=car;} if(L.add(y)) Pc[c].push_back(y); } }
  bool ch=true; while(ch&&S.dim()<k){ ch=false; Sp B=S; for(auto&v:W2.r) B.add(v); for(int c=0;c<P;c++){ int q=Pc[c].size(); if(!q) continue; Ma rj,rp; for(auto&p:Pc[c]){ rj.push_back(B.red(J(p))); rp.push_back(B.red(p)); }
      for(int a=0;a<P;a++){ Ma M(N,Ve(q)); for(int i=0;i<N;i++) for(int l=0;l<q;l++) M[i][l]=md(rj[l][i]-a*rp[l][i]); Ma K; if(kern(M,q,K)==q) continue; for(auto&x:K){ Ve p(N,0); for(int l=0;l<q;l++) p=comb(p,x[l],Pc[c][l]); if(S.add(p)) ch=true; } } } } return S.dim(); }
int rowsOf(const Sp&W,const Sp&W2,bool gen){ Sp S=W; if(gen) for(auto&v:W2.r) if(!v[N-1]) S.add(v); else for(auto&u:W2.r) if(&u!=&v&&u[N-1]) S.add(comb(u,md(-u[N-1]*iv[v[N-1]]),v)); return closureS(W,W2,S); }
int dimQ1(const Sp&A){ // in one more degree
  N++; Sp B; auto pad=[&](Ve v){v.resize(N,0); return v;}; for(auto&y:A.r){ Ve x=pad(y); B.add(x); B.add(J(x)); B.add(T(x)); } int d=B.dim(); N--; return d; }
int main(int n_,char**v_){ P=atoi(v_[1]); k=atoi(v_[2]); char MODE=n_>3?v_[3][0]:'0'; N=k+1; if(P<=k+3) return 1; for(int i=1;i<P;i++) for(int j=1;j<P;j++) if(i*j%P==1) iv[i]=j; int tot=0,best=0,full=0,nv=0; int hist[20]={0}, hs0[20]={0}, hq[20]={0}; setvbuf(stdout,0,_IOLBF,0);
  for(int n=3;n<=k+1;n++) for(int a=2;a<n;a++){ Ve p(n+2,0),q(n+2,0); p[a]=1; int gg=md(n*(n-a)); for(int j=a;j<n;j++){ q[j+1]=md((long long)(j*q[j]+gg*p[j])*iv[j+1]); p[j+1]=md((long long)q[j+1]*iv[md(a-j-1)]); }
    Ve y1(N,0),y2(N,0); for(int j=2;j<=n;j++){ y1[j-2]=md(j*p[j]); y2[j-2]=md(j*q[j]); } Sp U; U.add(y1); U.add(y2); Sp Q=U; for(auto&y:U.r){Q.add(J(y));Q.add(T(y));} if(U.dim()!=2||Q.dim()!=4) continue; // Q.dim()=3 or 4; 3: monomials
    // w in T_k with Jw, tw in Q
    Ma K=solve(Q,Q,0,0,0,true); Sp WW; for(auto&w:K) WW.add(w); Ma ex; { Sp c=U; for(auto&w:WW.r) if(c.add(w)) ex.push_back(w); } if(ex.empty()) continue;
    int d=ex.size(); int lines=1; for(int i=0;i<d;i++) lines*=P; for(int code=1;code<lines;code++){ int z=code,f=0; Ve w(N,0); for(int i=0;i<d;i++){int c=z%P; z/=P; if(!f) f=c; w=comb(w,c,ex[i]);} if(f!=1) continue; Sp W=U; W.add(w); bool mono=false; for(int i=0;i<k;i++){Ve e(N,0); e[i]=1; if(W.has(e)) mono=true;} if(mono) continue; Sp Q1=W; for(auto&y:W.r){Q1.add(J(y));Q1.add(T(y));} if(Q1.dim()!=5) continue; tot++;
      // candidates for v
      set<Ve> cand; Sp S0=W; if(MODE=='g') for(auto&v:Q1.r) if(!v[N-1]) S0.add(v); else for(auto&u:Q1.r) if(&u!=&v&&u[N-1]) S0.add(comb(u,md(-u[N-1]*iv[v[N-1]]),v)); closureS(W,Q1,S0); Sp B0=S0; for(auto&v:Q1.r) B0.add(v); hs0[S0.dim()-3]++; 
      auto addv=[&](const Ve&x){ Ve v=Q1.red(x); int q=0; while(q<N&&!v[q]) q++; if(q==N) return; int c=iv[v[q]]; for(auto&y:v) y=y*c%P; cand.insert(v); };
      auto span=[&](const Ma&G){ int m=G.size(); if(m>5){printf("large space %d\n",m); return;} int t=1; for(int i=0;i<m;i++) t*=P; for(int co=1;co<t;co++){int y=co,g=0; Ve x(N,0); for(int i=0;i<m;i++){int c=y%P;y/=P; if(!g) g=c; if(c) x=comb(x,c,G[i]);} if(g==1) addv(x);} };
      for(int a_=0;a_<P;a_++) for(int c=0;c<P;c++){ 
        for(int mu=0;mu<P;mu++){ Ma G=solve(Q1,B0,a_,c,mu,false); Sp g; for(auto&x:G){ g.add(Q1.red(comb(T(x),-c,x))); } if(g.dim()) span(g.r); }   // (t-c)p = v
        Ma G; { // (t-c)p in Q1, v = (J-a)p modulo S0
          Ma M(N,Ve(k,0)); for(int j=0;j<k;j++){Ve e(N,0); e[j]=1; Ve x=Q1.red(comb(T(e),-c,e)); for(int i=0;i<N;i++) M[i][j]=x[i];} Ma K2; kern(M,k,K2); Sp g; for(auto&x:K2){ x.resize(N,0); if(!S0.has(x)) g.add(Q1.red(comb(J(x),-a_,x))); } if(g.dim()){ for(auto&x:S0.r) g.add(Q1.red(x)); span(g.r);} } }
      int bw=0; for(auto&v:cand){ Sp W2=Q1; if(!W2.add(v)) continue; bool top=false,low=false; for(auto&x:W2.r){ if(x[N-1]) top=true; if(x[0]) low=true; } if(!top||(MODE!='n'&&!low)) continue; int dq=dimQ1(W2); hq[dq]++; if(MODE!='w'&&dq>9) continue; nv++; int r=rowsOf(W,W2,MODE=='g')-3; hist[r]++; bw=max(bw,r); if(r>best) best=r; if(r==k-3){ if(!full++) { printf("  complete: plane a=%d n=%d, dim Q_1(W2) = %d\n",a,n,dq); for(auto&x:W.r){printf("    W  "); for(int y:x) printf("%d ",y); printf("\n");} for(auto&x:W2.r){printf("    W2 "); for(int y:x) printf("%d ",y); printf("\n");} } } } printf("  W %d: plane a=%d n=%d, entries without v %d, spaces W2 %d, largest number of entries %d  (%.0f s)\n",tot,a,n,S0.dim()-3,(int)cand.size(),bw,(double)clock()/CLOCKS_PER_SEC); } }
  printf("P=%d k=%d: %d spaces W, %d spaces W2, rows needed %d, largest number of entries %d, complete systems %d\n",P,k,tot,nv,k-3,best,full); printf("  dim Q_1(W2):"); for(int i=0;i<20;i++) if(hq[i]) printf(" %d:%d",i,hq[i]); printf("\n  entries possible without v:"); for(int i=0;i<20;i++) if(hs0[i]) printf(" %d:%d",i,hs0[i]); printf("\n  entries for given W2:"); for(int i=0;i<20;i++) if(hist[i]) printf(" %d:%d",i,hist[i]); printf("\n"); }
