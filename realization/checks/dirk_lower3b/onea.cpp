// Lemma 5 of dirk/lower3: one a-stage.  All systems of rows r_1 (a-stage), r_2, r_3, ... with X = 0, modulo P, nodes and diagonal entries in F_P.
// usage: onea P k MAXB MAXROWS DROP     MAXB: largest number of b-stages.   P > k+3.
//   DROP 0: all conditions.  1: "D is diagonal" is dropped (control).  2: (d) is dropped (control).
// (d): A is injective on V_(k+1), equivalently no row of V_(k+1) acts as s^1 on T_(k+1) (such a row has rA = rD = 0, against (E)).
// Type O.  A functional f is the sequence f_n = f(t^n/n!).  V_k = K^m, unit rows e_1..e_m (entries at the stages of order >= k).
// b-row: r_i = e_i+q_1 e_1 (other coordinates removed with earlier rows of V_(k+1)), values for n <= k+1,
//        r_i A = a_i r_i + (any combination of earlier rows of V_k), relations for n <= k.
// c-row: r_i = e_i+q_1 e_1+sum over earlier b-stages of q_l e_l, values for n <= k+2,
//        r_i A = a_i r_i + (combination of earlier rows of V_(k+1)), r_i D in V_(k+1), relations for n <= k+1.   a_i is not assumed to be 0.
// Relations: f_(n+1) = (fA)_n, (n+1) f_(n+1) = (fD)_n.  For given a_i, c_i this is linear; all solutions are followed.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <string>
using namespace std; typedef long long ll; typedef vector<int> Ve; typedef vector<Ve> Ma;
int P,k,MAXB,MAXR,DROP; int iv[64]; inline int md(ll x){x%=P; return x<0?x+P:x;}
int kern(Ma&m,int nc,Ma&K){ int r=0,nr=m.size(); int pc[64]; for(int c=0;c<nc&&r<nr;c++){int p=-1; for(int i=r;i<nr;i++) if(m[i][c]){p=i;break;} if(p<0) continue; m[p].swap(m[r]); int q=iv[m[r][c]]; for(int j=c;j<nc;j++) m[r][j]=m[r][j]*q%P; for(int i=0;i<nr;i++) if(i!=r&&m[i][c]){int z=P-m[i][c]; for(int j=c;j<nc;j++) m[i][j]=(m[i][j]+z*m[r][j])%P;} pc[r++]=c;}
  K.clear(); vector<char> is(nc,0); for(int i=0;i<r;i++) is[pc[i]]=1; for(int f=0;f<nc;f++) if(!is[f]){Ve v(nc,0); v[f]=1; for(int i=0;i<r;i++) v[pc[i]]=(P-m[i][f])%P; K.push_back(v);} return r;}
int rk(Ma m,int nc){Ma K; return kern(m,nc,K);}
struct FM{ int nr,nc; short a[32][40]; };
int kernF(FM&m,Ma&K){ int r=0; int pc[40]; int W=m.nc; short*row[32]; for(int i=0;i<m.nr;i++) row[i]=m.a[i]; for(int c=0;c<W&&r<m.nr;c++){int p=-1; for(int i=r;i<m.nr;i++) if(row[i][c]){p=i;break;} if(p<0) continue; swap(row[p],row[r]); short q=iv[row[r][c]]; for(int j=0;j<W;j++) row[r][j]=row[r][j]*q%P; for(int i=0;i<m.nr;i++) if(i!=r&&row[i][c]){short z=P-row[i][c]; for(int j=0;j<W;j++) row[i][j]=(short)(row[i][j]+z*row[r][j])%P;} pc[r++]=c;}
  K.clear(); if(r==W) return r; vector<char> is(W,0); for(int i=0;i<r;i++) is[pc[i]]=1; for(int f=0;f<W;f++) if(!is[f]){Ve v(W,0); v[f]=1; for(int i=0;i<r;i++) v[pc[i]]=(P-row[i][f])%P; K.push_back(v);} return r;}
struct Row{char ty; int a,c; Ve v; Ve q; Ve Ac;}; // v: values n=1..(k,k+1,k+2); q: coordinates at earlier stages; Ac: coefficients of r_iA
struct S{vector<Row> r;};
map<string,ll> cnt,u5; map<string,S> ex; ll nstate=0; int bigker=0; map<string,ll> impl;
string ord(const S&s){string o; for(auto&r:s.r) o+=r.ty; return o;}
string supp(const S&s){ // is the span of the functionals spanned by unit functionals s^n ?  then list them
  Ma m; for(auto&r:s.r) m.push_back(Ve(r.v.begin(),r.v.begin()+k)); Ma K; int R=kern(m,k,K); string o; bool un=true; for(int i=0;i<R;i++){int nz=0,w=0; for(int j=0;j<k;j++) if(m[i][j]){nz++; w=j+1;} if(nz>1) un=false; o+="s^"+to_string(w)+" ";} return un?o:"not spanned by s^n"; }
void print(const S&s){ for(auto&r:s.r){ printf("      %c a=%d c=%d v=",r.ty,r.a,r.c); for(int x:r.v) printf("%d ",x); printf(" q="); for(int x:r.q) printf("%d ",x); printf(" A="); for(int x:r.Ac) printf("%d ",x); printf("\n"); } }
ll gapn=0,gapt=0; S gapex;
void go(S&s){ nstate++; string o=ord(s);
  if(o=="abbc"){ // rho = last row: is rho D in <rho, rho A>?   rho D-c rho = sum over b-stages l of q_l(c_l-c) r_l
    auto&r=s.r[3]; int y1=md(r.q[1]*(s.r[1].c-r.c)),y2=md(r.q[2]*(s.r[2].c-r.c)); gapt++; if(md(y1*r.Ac[2]-y2*r.Ac[1])){ if(!gapn++) gapex=s; } } if(!cnt[o]++) ex[o]=s; int m=s.r.size(); if(m>=4) u5[o+"  "+supp(s)]++; if(m>=3) for(int i=2;i<m;i++) if(s.r[i].ty=='c'&&s.r[i].a) impl[o]++;
  if(m>=MAXR) return; int nb=0; for(auto&r:s.r) nb+=r.ty=='b';
  for(int type=0;type<2;type++){ if(type==0&&nb>=MAXB) continue; int L=type?k+2:k+1, E=type?k+1:k; // number of values, of relations
    // unknowns: v (L), al (m: coefficients on r_1..r_m; for c without r_1), q_1, q_l (b-stages, only for c)
    vector<int> ql; ql.push_back(0); if(type) for(int l=1;l<m;l++) if(s.r[l].ty=='b') ql.push_back(l); int nq=ql.size(), nc=L+m+nq+(DROP==1?m:0);
    for(int a=0;a<P;a++) for(int c=0;c<P;c++){ Ma M; 
      for(int n=1;n<=E;n++){ Ve e(nc,0),f(nc,0); e[n]=1; e[n-1]=md(e[n-1]-a); f[n]=md(n+1); f[n-1]=md(f[n-1]-c);
        for(int l=0;l<m;l++){ if(type&&l==0) continue; e[L+l]=md(-s.r[l].v[n-1]); }
        if(DROP==1){ for(int l=0;l<m;l++){ if(type&&l==0) continue; f[L+m+nq+l]=md(-s.r[l].v[n-1]); } }
        else for(int z=0;z<nq;z++){ int l=ql[z]; int co=md(s.r[l].c-c); // q_l*co*e_l, e_l = r_l - x_l e_1
            if(l==0){ if(!type) f[L+m+z]=md(-(ll)co*s.r[0].v[n-1]); } else f[L+m+z]=md(-(ll)co*s.r[l].v[n-1]); } // the e_1-part vanishes for c (extra equation)
        M.push_back(e); M.push_back(f); }
      if(type){ Ve e(nc,0); e[L]=1; M.push_back(e); if(DROP!=1){ Ve g(nc,0); for(int z=0;z<nq;z++){ int l=ql[z]; int co=md(s.r[l].c-c); g[L+m+z]= l==0?co:md(-(ll)co*s.r[l].q[0]); } M.push_back(g);} }
      if(DROP==1){ for(int z=0;z<nq;z++){Ve e(nc,0); e[L+m+z]=1; M.push_back(e);} if(type){Ve e(nc,0); e[L+m+nq]=1; M.push_back(e);} }
      FM F; F.nr=M.size(); F.nc=nc; if(F.nr>32||nc>40) exit(2); for(int i=0;i<F.nr;i++) for(int j=0;j<nc;j++) F.a[i][j]=M[i][j];
      Ma K; kernF(F,K); int d=K.size(); if(!d) continue; if(d>4){ bigker++; }
      ll tot=1; for(int i=0;i<d;i++) tot*=P; for(ll code=1;code<tot;code++){ int co[16]; ll z=code; int f=0; for(int i=0;i<d;i++){co[i]=z%P; z/=P; if(!f) f=co[i];} if(f!=1) continue; Ve x(nc,0); for(int i=0;i<d;i++) if(co[i]) for(int j=0;j<nc;j++) x[j]=(x[j]+co[i]*K[i][j])%P;
        Ma T; for(auto&r:s.r) T.push_back(Ve(r.v.begin(),r.v.begin()+k)); T.push_back(Ve(x.begin(),x.begin()+k)); if(rk(T,k)<m+1) continue;
        if(DROP!=2){ Ma Y; for(int l=1;l<m;l++) Y.push_back(Ve(s.r[l].v.begin(),s.r[l].v.begin()+k+1)); Y.push_back(Ve(x.begin(),x.begin()+k+1)); Ve s1(k+1,0); s1[0]=1; Y.push_back(s1); if(rk(Y,k+1)<(int)Y.size()) continue; }
        Row r; r.ty=type?'c':'b'; r.a=a; r.c=c; r.v=Ve(x.begin(),x.begin()+L); r.Ac=Ve(x.begin()+L,x.begin()+L+m); r.q=Ve(m,0); for(int i=0;i<nq;i++) r.q[ql[i]]=x[L+m+i]; s.r.push_back(r); go(s); s.r.pop_back(); } } } }
int main(int n_,char**v_){ P=atoi(v_[1]); k=atoi(v_[2]); MAXB=atoi(v_[3]); MAXR=atoi(v_[4]); DROP=atoi(v_[5]); if(P<=k+3) return 1; for(int i=1;i<P;i++) for(int j=1;j<P;j++) if(i*j%P==1) iv[i]=j;
  // r_1 = e_1 and r_2 (a b-stage) together: r_2A = a r_2 + al e_1, r_2D = c r_2 + th e_1, th = x(c_1-c).  Scaling: c in {0,1}; a in {0,1} if c = 0.
  for(int c=0;c<2;c++) for(int a=0;a<(c?P:2);a++) for(int al=0;al<2;al++) for(int th=0;th<P;th++){ if(!al&&th!=1) continue; Ma M;
      for(int n=1;n<=k;n++){ Ve e(k+1,0); if(al){ e[n]=md(n+1-th); e[n-1]=md(-c+(ll)th*a); } else { e[n]=1; e[n-1]=md(-a);} M.push_back(e);} Ma K; kern(M,k+1,K); int d=K.size(); ll tot=1; for(int i=0;i<d;i++) tot*=P;
      for(ll code=1;code<tot;code++){ ll z=code; int f=0; Ve v(k+1,0); for(int i=0;i<d;i++){int co=z%P; z/=P; if(!f) f=co; for(int j=0;j<=k;j++) v[j]=(v[j]+co*K[i][j])%P;} if(f!=1) continue; Ve w(k); for(int n=1;n<=k;n++) w[n-1]= al? md(v[n]-a*v[n-1]) : md((n+1)*v[n]-c*v[n-1]);
        if(rk({w,Ve(v.begin(),v.begin()+k)},k)<2) continue; if(DROP!=2){ bool z=true; for(int n=1;n<=k;n++) z=z&&!v[n]; if(z) continue; }
        for(int c1=0;c1<P;c1++) for(int x=0;x<P;x++){ if(DROP!=1&&md(x*(c1-c))!=th) continue; if(DROP==1&&(c1||x)) continue; S s; Row r1,r2; r1.ty='a'; r1.a=0; r1.c=c1; r1.v=w; r2.ty='b'; r2.a=a; r2.c=c; r2.v=v; r2.q={x}; r2.Ac={al}; s.r={r1,r2}; go(s);} } }
  printf("P=%d k=%d at most %d b-stages, at most %d rows, DROP=%d: %lld states\n",P,k,MAXB,MAXR,DROP,nstate); if(bigker) printf("  kernels of dimension > 4: %d\n",bigker);
  int best=0; for(auto&q:cnt){ printf("  %-10s %lld%s\n",q.first.c_str(),q.second,impl.count(q.first)?"   (some c-stage implicit)":""); best=max(best,(int)q.first.size()); } for(auto&q:u5) printf("    span of the functionals: %s  %lld\n",q.first.c_str(),q.second);
  printf("  largest number of rows: %d\n",best); for(auto&q:ex) if((int)q.first.size()==best){ printf("    example %s\n",q.first.c_str()); print(q.second);} if(gapt&&!DROP){ printf("  order abbc: rho D not in <rho, rho A> in %lld of %lld systems\n",gapn,gapt); if(gapn) print(gapex); } }
