#include "family.hpp"
#include <chrono>
template<class T> void run(const Trees &tr, double c11, double r2, std::array<double,5> s, double r3_, double h6_, double h) {
  T x[5]; for(int i=0;i<5;i++) x[i]=s[i]; auto f=[&](T*x,T*r){ auto m=middle<T>(x[0],x[1],x[2],x[3],x[4]); for(int i=0;i<5;i++) r[i]=m.E[i]; };
  T last; bool ok=newton<T,5>(f,x,T(h),T(h)*T(h)*100<T(1e-30)?T(1e-30):T(h)*1e-3,30,T(0.1),&last); auto m=middle<T>(x[0],x[1],x[2],x[3],x[4]); with_x11(m,T(c11));
  printf("mid ok %d last %.1e: a %.12f x6 %.12f x8 %.12f x9 %.12f x10 %.12f d %.12f ka %.8f h8 %.12f rho %.8f sig %.8f  E %.1e %.1e %.1e %.1e %.1e\n",ok,(double)last,(double)m.a,(double)m.x6,(double)m.x8,(double)m.x9,(double)m.x10,(double)m.d,(double)m.ka,(double)m.h8,(double)m.rho,(double)m.sig,(double)m.E[0],(double)m.E[1],(double)m.E[2],(double)m.E[3],(double)m.E[4]);
  auto L=left_half<T>(m,m.a/3,T(c11)); T z[2]={T(r3_),T(h6_)}; auto g=[&](T*z,T*r){ auto R=right_half<T>(m,T(r2),z[0],z[1]); auto S=join(L,R); auto n=nonlinear(L,S); r[0]=n.F[0]; r[1]=n.F[1]; };
  ok=newton<T,2>(g,z,T(h),T(h)*T(h)*100<T(1e-30)?T(1e-30):T(h)*1e-3,30,T(0.1),&last); auto R=right_half<T>(m,T(r2),z[0],z[1]); auto S=join(L,R); auto n=nonlinear(L,S);
  auto M=tableau(L,R,S,n.th); double mx=0; for(auto&r:M.A)for(T v:r) mx=std::max(mx,(double)ab(v)); Method<double> D; for(int i=0;i<19;i++){D.b[i]=M.b[i];for(int j=0;j<19;j++)D.A[i][j]=M.A[i][j];}
  double e,C,e2,C2,ci; tr.eval(M,13,e,C,&ci); tr.eval(D,13,e2,C2); printf("nl ok %d last %.1e r3 %.14f h6 %.14f th %.14f F %.1e %.1e max|a| %.5f  e12 %.2e C13 %.6e inf %.3e| double e12 %.2e C13 %.6e\n",ok,(double)last,(double)z[0],(double)z[1],(double)n.th,(double)n.F[0],(double)n.F[1],mx,e,C,ci,e2,C2);
  auto t0=std::chrono::steady_clock::now(); for(int k=0;k<200;k++){T r[2];g(z,r);} auto t1=std::chrono::steady_clock::now(); for(int k=0;k<20;k++) tr.eval(D,13,e2,C2); auto t2=std::chrono::steady_clock::now(); for(int k=0;k<200;k++){T r[5];f(x,r);} auto t3=std::chrono::steady_clock::now();
  auto us=[](auto d){return std::chrono::duration<double,std::micro>(d).count();}; printf("time: nl %.1f us, trees(double) %.0f us, middle %.1f us\n",us(t1-t0)/200,us(t2-t1)/20,us(t3-t2)/200); }
int main(){ Trees tr(13); printf("trees of order 12: %d, order 13: %d, up to 12: %d\n",tr.first[13]-tr.first[12],tr.first[14]-tr.first[13],tr.first[13]);
  double a=0.5812831269209576; std::array<double,5> s={a,0.15409225377*a,1.83947328357*a,0.471654748786*a,1.560703026509*a};
  run<double>(tr,0.40292728377486053,1.1734821706923197,s,0.6642844967574544,0.7765503179002777,1e-7); run<ld>(tr,0.40292728377486053,1.1734821706923197,s,0.6642844967574544,0.7765503179002777,1e-9); run<quad>(tr,0.40292728377486053,1.1734821706923197,s,0.6642844967574544,0.7765503179002777,1e-16); }
