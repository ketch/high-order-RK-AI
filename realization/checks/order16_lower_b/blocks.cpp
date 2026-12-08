// blocks.cpp  TEST P M [DROP]     exhaustive search for counterexamples to the local claims, on blocks of M stages over the field with P elements.
// A block is a set of consecutive stages; all columns considered vanish before it. Only the hypotheses that are used are imposed:
// equations at the stages of the block and ranks ("one dimension less per stage"). Z = A^2-CA+AC.
//  L3  : column x, Zx = ZAx = ZCx = 0 and a(C)x+b(C)Ax+gA^2x = 0 with a = a2 t^2+t, b = b1 t+b0, b0 != 0.  Claim: A^2 x = 0 on every block.
//        DROP = zc, za, z: without ZCx = 0, ZAx = 0, Zx = 0; b0: also b0 = 0 (negative controls).
//  MO  : Cx = la Ax, Zx = 0.  Claim: Cx = 0.          DROP = z
//  S1  : Proposition 5, Step 1 (stages 14, 15).        Claim: no block.
//  P5  : Proposition 5, Steps 2 to 4 (stages 14..17).  Claims: nodes of 14..16 are z, z, 0 with z != 0; ZAU != 0 at 17 if a_(15,14) = 0.
//        DROP = mo (monomials allowed), rk (no rank conditions)
//  L7  : Lemma 7 and the case a != 0 of Proposition 9 (stages 16, 17, 18).
//  L8  : Lemma 8. Claim: A^2 W = 0 on every block.     DROP = za
//  L10 : Lemma 10 (stages 12..15), then stage 16.      DROP = k (without the two uses of K)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
using namespace std;
int P,M; string T,DR; long nblocks[8],bad; map<string,long> cnt;
inline int md(long a){a%=P; return a<0?a+P:a;}
int iv(int a){int r=1,e=P-2,b=a; while(e){if(e&1)r=r*b%P; b=b*b%P; e>>=1;} return r;}
int rk(vector<vector<int>> A){ int r=0; if(A.empty()) return 0; int n=A[0].size(); for(int c=0;c<n&&r<(int)A.size();c++){ int i=r; while(i<(int)A.size()&&!A[i][c]) i++; if(i==(int)A.size()) continue; swap(A[i],A[r]); int k=iv(A[r][c]); for(int s=r+1;s<(int)A.size();s++) if(A[s][c]){ int f=A[s][c]*k%P; for(int j=c;j<n;j++) A[s][j]=md(A[s][j]-(long)f*A[r][j]); } r++; } return r; }
int a[8][8],c[8];
// one column x at stage i: values of x, Ax, ACx, AC^2x, A^2x, ACAx, A^2Cx, A^3x
struct Col{ int x[8],o[8],cx[8],ccx[8],u[8],co[8],acx[8],au[8];
  void at(int i){ long s[7]={0}; for(int j=0;j<i;j++){ int q=a[i][j]; if(!q) continue; s[0]+=q*x[j]; s[1]+=q*c[j]*x[j]; s[2]+=q*(c[j]*c[j]%P)*x[j]; s[3]+=q*o[j]; s[4]+=q*c[j]*o[j]; s[5]+=q*cx[j]; s[6]+=q*u[j]; }
    o[i]=s[0]%P; cx[i]=s[1]%P; ccx[i]=s[2]%P; u[i]=s[3]%P; co[i]=s[4]%P; acx[i]=s[5]%P; au[i]=s[6]%P; }
  int Z(int i){return md(u[i]-c[i]*o[i]+cx[i]);} int ZC(int i){return md(acx[i]-c[i]*cx[i]+ccx[i]);} int ZA(int i){return md(au[i]-c[i]*u[i]+co[i]);} };
Col X[2];
template<class F> void rows(int i,int j,F f){ if(j==i){ f(); return; } for(int q=0;q<P;q++){ a[i][j]=q; rows(i,j+1,f); } }
void show(const char*s,int n,int w){ if(bad+cnt[string("shown ")+s]>=2) return; cnt[string("shown ")+s]++; printf("  example %s: nodes",s); for(int i=0;i<n;i++) printf(" %d",c[i]); printf("; A:"); for(int i=1;i<n;i++){ for(int j=0;j<i;j++) printf(" %d",a[i][j]); printf(" |"); } for(int k=0;k<w;k++){ printf(" col%d:",k); for(int i=0;i<n;i++) printf(" %d",X[k].x[i]); } printf("\n"); }
int a2,b1_,b0_,g_;
void L3(int i){ if(i==M) return; for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ Col&x=X[0]; x.at(i); if(DR!="z"&&x.Z(i)) return; if(DR!="zc"&&x.ZC(i)) return; if(DR!="za"&&x.ZA(i)) return; int C=c[i];
    for(x.x[i]=(i?0:1);x.x[i]<(i?P:2);x.x[i]++){ if(!x.x[i]&&!x.o[i]) continue; if(md((long)(a2*C+1)*C%P*x.x[i]+(b1_*C+b0_)*x.o[i]+g_*x.u[i])) continue; nblocks[i+1]++; if(x.u[i]){ show("A^2x != 0",i+1,1); bad++; continue; } int s=c[i]; L3(i+1); c[i]=s; } }); }
int la; void MO(int i){ if(i==M) return; for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ Col&x=X[0]; x.at(i); if(DR!="z"&&x.Z(i)) return; for(x.x[i]=0;x.x[i]<P;x.x[i]++){ if(!x.x[i]&&!x.o[i]) continue; if(md(c[i]*x.x[i]-la*x.o[i])) continue; nblocks[i+1]++; if(c[i]*x.x[i]%P){ show("Cx != 0",i+1,1); bad++; continue; } int s=c[i]; MO(i+1); c[i]=s; } }); }
int be,ga,r2; void S1(int i){ for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ Col&x=X[0]; x.at(i); if(x.Z(i)||x.ZA(i)) return; for(x.x[i]=0;x.x[i]<P;x.x[i]++){ if(md(c[i]*x.x[i]+be*c[i]*x.o[i]+ga*x.u[i]+r2*x.o[i])) continue;
    vector<vector<int>> E; for(int j=0;j<=i;j++) E.push_back({x.x[j],x.o[j],c[j]*x.o[j]%P,x.u[j]}); if(rk(E)!=i+1) continue; nblocks[i+1]++; if(i==1){ show("rank 2",2,1); bad++; } else { int s=c[i]; S1(i+1); c[i]=s; } } }); }
int m0[2][2],m1[2][2],zz;
bool rel(int i){ for(int k=0;k<2;k++){ long s=c[i]*X[k].x[i]; for(int l=0;l<2;l++) s+=m0[k][l]*X[l].x[i]+m1[k][l]*X[l].o[i]; if(md(s)) return false; } return true; }
void P5(int i){ if(i==M) return; for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ for(int k=0;k<2;k++){ X[k].at(i); if(X[k].Z(i)) return; }
    for(X[0].x[i]=0;X[0].x[i]<P;X[0].x[i]++) for(X[1].x[i]=0;X[1].x[i]<P;X[1].x[i]++){ if(!rel(i)) continue; vector<vector<int>> E,G; for(int j=0;j<=i;j++){ E.push_back({X[0].x[j],X[1].x[j],X[0].o[j],X[1].o[j]}); G.push_back({X[0].o[j],X[1].o[j],X[0].u[j],X[1].u[j]}); }
      if(DR!="rk"){ if(i<3&&rk(E)!=i+1) continue; if(i==2&&rk(G)<1) continue; if(i==3&&(rk(G)<2||rk(E)<3)) continue; } nblocks[i+1]++;
      if(i==2){ int z=0,o=0; for(int j=0;j<3;j++){ z+=c[j]==zz; o+=c[j]==0; } if(!(zz&&z==2&&o==1)){ show("other nodes",3,2); bad++; continue; } cnt[a[1][0]?"blocks 14..16 with a_(15,14) != 0":"blocks 14..16 with a_(15,14) = 0"]++; if(a[1][0]){ if(a[2][0]||a[2][1]){ show("16 coupled",3,2); bad++; } continue; } }
      if(i==3){ if(!X[0].ZA(3)&&!X[1].ZA(3)){ show("ZAU = 0 at 17",4,2); bad++; } continue; }
      int s=c[i]; int s0=X[0].x[i],s1=X[1].x[i]; P5(i+1); c[i]=s; X[0].x[i]=s0; X[1].x[i]=s1; } }); }
void L7(){ for(c[0]=0;c[0]<P;c[0]++) for(c[1]=0;c[1]<P;c[1]++) for(a[1][0]=0;a[1][0]<P;a[1][0]++){ X[0].x[0]=1; X[0].x[1]=0; X[1].x[0]=0; X[1].x[1]=1; bool ok=true; for(int k=0;k<2;k++){ X[k].at(0); X[k].at(1); ok&=!X[k].Z(1); } if(!ok) continue; nblocks[2]++;
    for(c[2]=0;c[2]<P;c[2]++) rows(2,0,[&]{ for(int k=0;k<2;k++){ X[k].at(2); if(X[k].Z(2)) return; } nblocks[3]++; if(X[0].ZA(2)||X[1].ZA(2)){ bad++; show("ZAW != 0 at 18",3,2); } if(a[1][0]&&(c[0]!=c[1]||a[2][1]||(c[2]!=c[0]&&a[2][0]))){ bad++; show("case a != 0",3,2); } if(a[1][0]) cnt["blocks with a != 0"]++; }); } }
void L8(int i){ if(i==M) return; for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ for(int k=0;k<2;k++){ X[k].at(i); if(X[k].Z(i)||(DR!="za"&&X[k].ZA(i))) return; }
    for(X[0].x[i]=0;X[0].x[i]<P;X[0].x[i]++) for(X[1].x[i]=0;X[1].x[i]<P;X[1].x[i]++){ if(!X[0].x[i]&&!X[1].x[i]&&!X[0].o[i]&&!X[1].o[i]) continue; if(!rel(i)) continue; nblocks[i+1]++; if(X[0].u[i]||X[1].u[i]){ show("A^2W != 0",i+1,2); bad++; continue; } int s=c[i],s0=X[0].x[i],s1=X[1].x[i]; L8(i+1); c[i]=s; X[0].x[i]=s0; X[1].x[i]=s1; } }); }
void L10(int i){ Col&x=X[0]; for(c[i]=0;c[i]<P;c[i]++) rows(i,0,[&]{ x.at(i); if(x.Z(i)||x.ZC(i)||x.ZA(i)) return; for(x.x[i]=(i?0:1);x.x[i]<(i?P:2);x.x[i]++){ 
    if(i<4){ vector<vector<int>> S6,S7,S8; for(int j=0;j<=i;j++){ int C=c[j]; S6.push_back({x.x[j],C*x.x[j]%P,x.o[j]}); S7.push_back({x.x[j],C*x.x[j]%P,C*C*x.x[j]%P,x.o[j],C*x.o[j]%P,x.u[j]}); S8.push_back({x.o[j],C*x.o[j]%P,C*C*x.o[j]%P,x.u[j],C*x.u[j]%P,x.au[j]}); }
      if(i<2&&rk(S6)!=i+1) continue; if(rk(S7)!=i+1) continue; if(DR!="k"&&i>=2&&rk(S8)<i-1) continue; nblocks[i+1]++; }
    if(i==3){ // claim, for the stages 12, 13, 14 in any order: node w twice, node y once, c_15 = y != w; couplings
      int one=-1; for(int j=0;j<3;j++){ int m=0; for(int l=0;l<3;l++) m+=c[l]==c[j]; if(m==1) one=j; } int tw=-1,tw2=-1; for(int j=0;j<3;j++) if(j!=one){ if(tw<0) tw=j; else tw2=j; }
      bool ok=one>=0&&c[tw]==c[tw2]&&c[3]==c[one]; if(ok) ok=a[3][one]&&!a[3][tw]&&!a[3][tw2]&&a[tw2][tw]&&!a[max(one,tw)][min(one,tw)]&&!a[max(one,tw2)][min(one,tw2)]; if(ok) ok=x.x[one]&&x.x[tw]&&!x.o[one]&&!x.o[tw]&&x.o[tw2]&&x.o[3]&&!x.u[0]&&!x.u[1]&&!x.u[2]&&!x.u[3];
      if(!ok){ bad++; show("other structure",4,1); continue; } cnt["blocks 12..15 as in Lemma 10"]++; if(M<5) continue; }
    if(i==4){ // stage 16: c_16 != c_15, a_(16,15) = 0, B_16 != 0  =>  A^2 v = 0 at 16
      int w=c[3]==c[0]?(c[1]==c[3]?c[2]:c[1]):c[0]; if(c[4]==c[3]||a[4][3]) continue; if(c[4]==w||!x.x[4]) continue; nblocks[5]++; if(x.u[4]){ bad++; show("A^2v != 0 at 16",5,1); } continue; }
    int s=c[i],s0=x.x[i]; L10(i+1); c[i]=s; x.x[i]=s0; } }); }
int main(int ac,char**av){ T=av[1]; P=atoi(av[2]); M=atoi(av[3]); if(ac>4) DR=av[4];
  if(T=="L3") for(a2=0;a2<P;a2++) for(b1_=0;b1_<P;b1_++) for(b0_=(DR=="b0"?0:1);b0_<(DR=="b0"?1:P);b0_++) for(g_=0;g_<P;g_++) L3(0);
  if(T=="MO") for(la=0;la<P;la++) MO(0);
  if(T=="S1") for(be=0;be<P;be++) for(ga=0;ga<P;ga++) for(r2=1;r2<P;r2++) S1(0);
  if(T=="L7") L7(); if(T=="L10") L10(0);
  if(T=="P5"||T=="L8") for(int form=0;form<(T=="P5"?P:P*P);form++){ memset(m0,0,sizeof m0); if(T=="P5"){ zz=form; if(form) m0[0][0]=md(-form); else m0[0][1]=1; } else { m0[0][0]=md(-(form/P)); m0[1][1]=md(-(form%P)); if(form/P>form%P) continue; }
    for(int q=0;q<P*P*P*P;q++){ int e=q; for(int k=0;k<4;k++){ m1[k/2][k%2]=e%P; e/=P; }
      if(T=="P5"){ // lowest powers: M0 y0 = 0, (rho+M1)y0 in im M0, rho != 0.  form z: y0 = e_2, m1[1][1] = -rho.  nilpotent form: y0 = e_1, im M0 = <e_1>: m1[1][0] = 0
        if(form&&m1[1][1]==0) continue;   // nilpotent form: the condition m1[1][0] = 0 is NOT imposed (it would contradict (Mo) at once), so the argument with stages is tested
        // no row l with l M0 = 0, l M1 = la l (Mo).  both forms: l = (0,1), so m1[1][0] != 0
        if(DR!="mo"&&m1[1][0]==0) continue; P5(0); } else L8(0); } }
  printf("%s P=%d M=%d drop=%s: blocks by length",T.c_str(),P,M,DR.empty()?"-":DR.c_str()); for(int i=1;i<=M;i++) printf(" %ld",nblocks[i]); printf("; COUNTEREXAMPLES: %ld\n",bad); for(auto&x:cnt) if(x.first.substr(0,5)!="shown") printf("    %s: %ld\n",x.first.c_str(),x.second); }
