// Verify a derivative-scaled residue table from scratch. One good prime
// is a witness only for open conditions. All polynomial equalities are exact.
#include "arith.hpp"
using Z=PolyQ;
static Z y[41],n[7];
static long AA[]={0,54,-675,3300,-7425,7722,-3003};
static long B[]={0,-54,1350,-9900,29700,-38610,18018};
static long G[]={0,1566,-26550,148500,-362340,398970,-162162};
static Z dot(long*g,const Z*v){Z t;for(int j=1;j<=6;j++)t=t+g[j]*v[j];return t;}
static void moments(const char*file,long a,long b){
 FILE*fp=fopen(file,"r");assert(fp);
 fmpq_t x,t;fmpq_init(x);fmpq_init(t);
 for(int j=0;j<23;j++){
   int m;assert(fscanf(fp,"%d",&m)==1);
   while(m--){
     long r,l,u,v;assert(fscanf(fp,"%ld%ld%ld%ld",&r,&l,&u,&v)==4);if(j<17)continue;
     fmpq_set_si(x,a,b);fmpq_pow_si(x,x,r);fmpq_set_si(t,u,v);fmpq_mul(x,x,t);
     fmpq_poly_get_coeff_fmpq(t,n[j-16].f,l);fmpq_add(t,t,x);fmpq_poly_set_coeff_fmpq(n[j-16].f,l,t);
   }
 }
 fmpq_clear(x);fmpq_clear(t);fclose(fp);
}
static void certify(const Curve& C,int part){
 const Z&v=y[0];const Z&D=y[1],&c=y[2],&T=y[3],&s=y[4],&beta=y[5],&tau=y[6];
 Z*F=y+23;Z R[2][7],L[2][2];
 for(int i=0;i<2;i++){
   for(int j=1;j<=6;j++)R[i][j]=y[6+6*i+j];
   for(int j=0;j<2;j++){
     assert(same(R[i][5+j],i==j?v:Z(0)));
     L[i][j]=y[19+2*i+j];
   }
 }
 assert(same(F[0],v)&&same(F[1],D)&&same(F[3],c));
 Z vv=v*v,DT=D*T,W=c*T;
 Z U[7],M[7];
 for(int j=1;j<=6;j++)U[j]=n[j]*F[3*(j-1)];
 U[0]=dot(AA,U);M[0]=vv*dot(B,U)+W*dot(G,U);
 for(int j=1;j<=6;j++)M[j]=j*(W*U[j-1]-vv*U[j]);
 // U has weight one, M has weight three.
 if(part==0){
   for(int i=2;i<18;i++)if(i!=3)
     assert(C.zero(F[i]*v-(i%3?F[i-1]*D:F[i-3]*c)));
   assert(!C.zero(F[2]*v-D*D+1));progress("monomials and negative control");
   assert(C.zero(c*(D*(M[0]+((s-2*v)*v)*U[0])-2*T*vv*U[0])+((6*v-2*s-beta)*vv*vv)*n[1]));
   for(int j=2;j<=6;j++){
     Z r=j*((D*s-(j+1)*(D+T)*v)*n[j-1])+((j+1)*((j+2)*v-s)-beta)*v*n[j];
     if(j==2)r=vv*r+2*DT*c*U[0];else r=r+(j*(j-1))*DT*n[j-2];
     assert(C.zero(r));
   }
   progress("six scalar equations");
 }
 if(part==1||part==2){
   const Z*w=part==1?U:M;Z H[2],P[2];
   for(int i=0;i<2;i++){
      Z a,b;
      H[i]=dot(G,w)*R[i][1];
      for(int j=1;j<=6;j++){
        a=a+w[j]*R[i][j];Z r=w[j-1]*R[i][j];
        b=b+j*r;P[i]=P[i]+(j*j)*r;
        if(j>=2)H[i]=H[i]+(j*(j-1))*(w[j-2]*R[i][j]);
      }
      assert(C.zero(a)&&C.zero(b));progress("kernel");
   }
   for(int i=0;i<2;i++)assert(C.zero(P[i]*v-L[i][0]*H[0]-L[i][1]*H[1]));
   progress("L H = T0");
 }
 if(part==3){
   Z S[2][2];
   for(int i=0;i<2;i++){
      auto q=[&](int j){return L[i][0]*R[0][j]+L[i][1]*R[1][j];};
      Z t=q(1);
      S[i][0]=6*(R[i][5]*v-q(6))-AA[5]*t;
      S[i][1]=7*(R[i][6]*v)-AA[6]*t;
   }
   progress("S");
   Z x=S[0][0]+S[1][1],b=L[0][0]*S[0][0]+L[0][1]*S[1][0]+L[1][0]*S[0][1]+L[1][1]*S[1][1];
   Z a0=b-x*L[0][0],a1=b-x*L[1][1];progress("trace entries");
   Z test=a0*a1-(x*L[0][1])*(x*L[1][0])-tau*(vv*vv*v);
   progress("trace products");
   assert(C.zero(test));progress("trace exact");
 }
}
#include <cstdint>
static std::vector<unsigned> payload;
#include "probe_sample.hpp"
static void witness(const Curve&C,const char*input,int a,int b,unsigned ell){
 assert(ell>10000&&ell<(1u<<31)&&n_is_prime(ell));prime=p=ell;
 m=1;for(int i=0;i<5;i++)m*=2-p*m;m=-m;one=to(1);
 nmod_init(&mod,p);nmod_poly_init(relation,p);nmod_poly_init(rev,p);
 FILE*fp=fopen(input,"r");assert(fp);init(fp);fclose(fp);
 slope=0;degree=324;count=571;
 fibre(nmod_div((a+long(p))%p,b,mod),"witness");
 E g;fmpz_poly_get_nmod_poly(g.p,C.C);assert(g.p->length==325);
 nmod_poly_make_monic(g.p,g.p);assert(nmod_poly_equal(g.p,relation));
 assert(payload.size()==324*41);
 for(int j=0;j<41;j++){
   assert(fmpz_fdiv_ui(y[j].f->den,p));fmpq_poly_get_nmod_poly(g.p,y[j].f);
   for(int i=0;i<324;i++)assert(nmod_poly_get_coeff_ui(g.p,i)==payload[j*324+i]);
 }
 nmod_poly_clear(relation);nmod_poly_clear(rev);progress("unit witness");
}
int main(int argc,char**argv){
 assert(argc==8);int a=atoi(argv[3]),b=atoi(argv[4]),part=atoi(argv[7]);
 assert(part>=-1&&part<=3&&a>=-1000&&a<=1000&&b>0&&b<=1000);
 Curve C(argv[1],a,b);moments(argv[2],a,b);
 FILE*fp=fopen(argv[5],"r");assert(fp);for(auto&i:y)i=readblock(fp);fclose(fp);
 witness(C,argv[2],a,b,strtoul(argv[6],nullptr,10));
 for(int i=0;i<=3;i++)if(part==-1||part==i)certify(C,i);
 printf("OK %d/%d part %d\n",a,b,part);
}
