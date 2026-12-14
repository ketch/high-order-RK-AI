// Interpolate the node norm and a pseudo-remainder over a prime field.
// Input from input.py. No splitting of the 324- or 612-sheet algebra.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main round5_trace_main
#include "../../round5/trace.cpp"
#undef main
#pragma GCC diagnostic pop
#include <flint/ulong_extras.h>
#include <ctime>
#include <cstring>
#include <cstdint>
#include "characteristic.hpp"
using u=uint32_t;using w=uint64_t;
static u p,m,one;
static inline u add(u a,u b){u t=a+b;return t>=p?t-p:t;}
static inline u sub(u a,u b){u t=a+p-b;return t>=p?t-p:t;}
static inline u mul(u a,u b){w x=w(a)*b;u y=u(x)*m;u z=(x+w(y)*p)>>32;return z>=p?z-p:z;}
static u to(u a){return (w(a)<<32)%p;}
static u power(u a,u b){u z=one;for(;b;b>>=1,a=mul(a,a))if(b&1)z=mul(z,a);return z;}
struct Reject{};
static u inv(u x){if(!x)throw Reject{};return to(nmod_inv(mul(x,1),mod));}
// D^3 = r0+r1 D+r2 D^2
struct A{u x=0,y=0,z=0;};
static A r;
static A shift(A a){return {mul(a.z,r.x),add(a.x,mul(a.z,r.y)),add(a.y,mul(a.z,r.z))};}
static A operator+(A a,A b){return {add(a.x,b.x),add(a.y,b.y),add(a.z,b.z)};}
static A operator-(A a,A b){return {sub(a.x,b.x),sub(a.y,b.y),sub(a.z,b.z)};}
static A operator*(A a,u b){return {mul(a.x,b),mul(a.y,b),mul(a.z,b)};}
static A operator*(A a,A b){A d=shift(a);return a*b.x+d*b.y+shift(d)*b.z;}
static A operator*(int n,A a){return a*to(n);}
static A adj(A a){
 A b=shift(a),c=shift(b);
 return {sub(mul(b.y,c.z),mul(b.z,c.y)),sub(mul(a.z,c.y),mul(a.y,c.z)),sub(mul(a.y,b.z),mul(a.z,b.y))};
}
static A invert(A a){A b=adj(a);return b*inv((a*b).x);}
static E operator*(int n,const E&a){return scale(a,n);}
static u cn[3][7];
template<class T> static void rows(T D,T t,T s,T be,T h,T *n,T *P,T *Q){
 T v=2*(D*t),N[7];
 N[0]=2*((3*(D*h+t)-D*s)*n[0])+(be-3*(4*h-s))*n[1];
 for(int j=1;j<=6;j++)N[j]=v*n[j-1];
 P[0]=T{}-N[0];
 Q[0]=(D*(s-2*h)-2*t)*N[0]-(2*(s-3*h)+be)*N[1];
 T a=D*t,b=D*h;
 for(int j=1;j<=6;j++){
    P[j]=N[j]*cn[0][j];Q[j]=Q[j]+(b*N[j])*cn[1][j];Q[j+1]=(a*N[j])*cn[2][j];
 }
}
// A regular Euclidean chain has degrees 7,6,...,0, hence even sign
// throughout. For the scalar resultant, multiply by lc(divisor)^2.
static A resultant(A *P,A *Q){
 A prod{one};
 for(int j=6;j>=1;j--){
    A iv=invert(P[j]);prod=prod*P[j];
    A q=Q[j+1]*iv,h=(Q[j]-q*P[j-1])*iv;
    Q[0]=Q[0]-h*P[0];
    for(int i=1;i<j;i++)Q[i]=Q[i]-h*P[i]-q*P[i-1];
    std::swap(P,Q);
 }
 return prod*prod*P[0];
}
static array<Poly,30> raw;
static int slope,degree,count,exps[7]={82,82,50,7,7,19,3};
static u cm[3][7],usual[3][7];
static void init(FILE*fp){
 for(auto& f:raw){int n;assert(fscanf(fp,"%d",&n)==1);while(n--){
   int i,j;assert(fscanf(fp,"%d%d",&i,&j)==2);f.push_back({i,j,read_rat(fp)});
 }}
 // The round-five loader expects 11 polynomials first. Read only the
 // pairing and build the same Gram matrix here.
 for(auto& row:pairing_inverse)for(auto& x:row)x=read_rat(fp);
 for(int i=0;i<9;i++)for(int j=0;j<9;j++){
   ulong g=nmod_inv(i+j+1,mod);for(int l=1;l<=i;l++)g=nmod_div(nmod_mul(g,l,mod),l+j,mod);gram[i][j]=g;
 }
 inv56=nmod_inv(56,mod);
 for(int j=1;j<=6;j++){
    ulong b=nmod_mul(inv56,pairing_inverse[0][j-1],mod),a=0,d=0;
    for(int i=0;i<6;i++){
       ulong z=nmod_div(pairing_inverse[i][j-1],i+2,mod);
       d=nmod_add(d,z,mod);a=nmod_add(a,nmod_div(z,i+3,mod),mod);
    }
    usual[0][j]=a;usual[1][j]=b;usual[2][j]=nmod_sub(d,b,mod);
    for(int i=0;i<3;i++)cm[i][j]=to(usual[i][j]);
 }
}
static E by_line(const Poly &f,ulong k){
 vector<ulong>b(30,1);for(int i=1;i<30;i++)b[i]=nmod_mul(b[i-1],k,mod);
 if(!slope)return slice(f,b);
 E out;
 for(auto z:f){
    ulong h=1;
    for(int i=0;i<=z.i;i++){
       ulong v=nmod_mul(nmod_mul(z.coeff,h,mod),b[z.i-i],mod);
       nmod_poly_set_coeff_ui(out.p,z.j+i,nmod_add(nmod_poly_get_coeff_ui(out.p,z.j+i),v,mod));
       h=nmod_div(nmod_mul(h,(z.i-i)*slope,mod),i+1,mod);
    }
 }
 return out;
}
static void grid(const array<vector<u>,30>&a,u X,u *out){
 u e[30]={};for(int i=0;i<30;i++)for(u v:a[i])e[i]=add(mul(e[i],X),v);
 u denom=one;for(int j=0;j<7;j++)denom=mul(denom,power(e[23+j],exps[j]));
 u z=sub(0,inv(e[3]));r={mul(e[0],z),mul(e[1],z),mul(e[2],z)};
 auto h=[&](int j)->A{return {e[j],e[j+1],e[j+2]};};
 A D{0,one},n[6],P[7],Q[8];
 for(int j=0;j<6;j++)n[j].x=e[j+17];
 rows(D,h(4),h(7),h(10)+r*e[13],h(14),n,P,Q);
 A R=resultant(P,Q);u H=mul((R*adj(R)).x,power(e[3],57));
 A t=R*power(e[3],55);
 out[0]=mul(H,inv(denom));out[1]=t.x;out[2]=t.y;out[3]=t.z;
}
static E remainder(const E& a){E z;nmod_poly_rem(z.p,a.p,relation);return z;}
static E linear(E *P,E*Q){
 for(int j=6;j>=2;j--){
   E iv=inverse(P[j]),q=Q[j+1]*iv,h=(Q[j]-q*P[j-1])*iv;
   Q[0]=Q[0]-h*P[0];for(int i=1;i<j;i++)Q[i]=Q[i]-h*P[i]-q*P[i-1];
   std::swap(P,Q);
 }
 return (E()-P[0])*inverse(P[1]);
}
static E eval(const E* a,int d,const E& x){E y=a[d];while(d--)y=y*x+a[d];return y;}
static void fibre(ulong k,const char* mode){
 bool full=*mode,legacy=!strcmp(mode,"legacy"),traces=!strcmp(mode,"traces"),search=!strcmp(mode,"search");
 E e[30];array<vector<u>,30>a;
 for(int i=0;i<30;i++){
   e[i]=by_line(raw[i],k);
   for(int j=e[i].p->length;j-->0;)a[i].push_back(to(e[i].p->coeffs[j]));
 }
 vector<ulong> xs,vs[4];
 memcpy(cn,cm,sizeof(cn));
 for(u x=2;(int)xs.size()<count+4;x++){
   if(x>=p||x>count+110)throw std::domain_error("grid");
   u z[4];try{grid(a,to(x),z);}catch(Reject){continue;}
   xs.push_back(x);for(int j=0;j<4;j++)vs[j].push_back(mul(z[j],1));
 }
 E h[4];
 for(int j=0;j<4;j++){
    int n=j?count:degree+1;
    nmod_poly_interpolate_nmod_vec_fast(h[j].p,xs.data(),vs[j].data(),n);
    for(int l=0;l<4;l++)assert(nmod_poly_evaluate_nmod(h[j].p,xs[count+l])==vs[j][count+l]);
 }
 if(nmod_poly_degree(h[0].p)!=degree)throw std::domain_error("degree");
 install(h[0]);E derivative,g;
 nmod_poly_derivative(derivative.p,legacy?relation:h[0].p);
 nmod_poly_gcd(g.p,relation,derivative.p);if(nmod_poly_degree(g.p)>0)throw std::domain_error("ramified");
 for(int j=1;j<=3;j++)h[j]=remainder(h[j]);
 E i2=inverse(h[3]),a1=h[2]*i2,a0=h[1]*i2;
 E l1=(a1*a1-a0)*e[3]+e[1]-a1*e[2],l0=a1*a0*e[3]+e[0]-a0*e[2];
 E D=(E()-l0)*inverse(l1);
 assert(!eval(e,3,D)&&!eval(h+1,2,D));
 E t=eval(e+4,2,D),s=eval(e+7,2,D),be=eval(e+10,3,D),u0=eval(e+14,2,D);
 E P[7],Q[8];memcpy(cn,usual,sizeof(cn));
 rows(D,t,s,be,u0,e+17,P,Q);E A1[7],A2[8];std::copy(P,P+7,A1);std::copy(Q,Q+8,A2);
 E c=linear(A1,A2);assert(!eval(P,6,c)&&!eval(Q,7,c));
 E z=E(1)-c*t*inverse(u0);
 Vec f;E pow(1);
 for(int j=0;j<6;j++){E m=e[17+j]*pow;for(int i=0;i<6;i++)f[i+1]=f[i+1]+scale(m,pairing_inverse[i][j]);pow=pow*c;}
 Output o=reflected(f,z);
 if(!strcmp(mode,"char")){
    E a=characteristic(o.trace,degree);
    printf("%lu",k);
    for(int j=0;j<=degree;j++)printf(" %lu",nmod_poly_get_coeff_ui(a.p,j));
    puts("");return;
 }
 if(!strcmp(mode,"degrees")){
    auto ratio=[](const E& a,const E& b)->ulong{
       ulong den=norm(b);if(!den)throw std::domain_error("norm");return nmod_div(norm(a),den,mod);
    };
    auto lin=[](const Vec& v,int x){E y;for(int i=6;i>=1;i--)y=scale(y,x)+v[i];return y;};
    auto wedge=[&](const Vec& v,const Vec& b,int x,int y){return lin(v,x)*lin(b,y)-lin(v,y)*lin(b,x);};
    auto pl=[&](const Vec& v,const Vec& b){return ratio(wedge(v,b,37,53),wedge(v,b,61,73));};
    E sc=s*inverse(u0);Vec v=dop(f,z);for(int i=1;i<=6;i++)v[i]=v[i]+sc*f[i];
    ulong out[]={ratio(c+E(31),c+E(37)),ratio(D+E(41),D+E(67)),ratio(z+E(37),z+E(43)),
       ratio(lin(f,37),lin(f,61)),ratio(lin(v,43),lin(v,83)),pl(f,v),pl(o.N[0],o.N[1])};
    printf("%lu",k);for(ulong v:out)printf(" %lu",v);puts("");return;
 }
 if(search){
    E h0;nmod_poly_gcd(h0.p,relation,o.trace.p);
    if(nmod_poly_degree(h0.p)==1){
      ulong x=nmod_neg(nmod_poly_get_coeff_ui(h0.p,0),mod);
      printf("%u %lu %lu %lu %lu\n",p,k,x,nmod_poly_evaluate_nmod(D.p,x),nmod_poly_evaluate_nmod(c.p,x));fflush(stdout);
    }
    return;
 }
 E value=derivative*inverse(o.trace);
 printf("%lu",k);
 if(traces){
   E X;nmod_poly_set_coeff_ui(X.p,1,1);
   auto top=[&](const E& v){return nmod_poly_get_coeff_ui(v.p,degree-1);};
   E q=scale(value,nmod_inv(*nmod_poly_lead(h[0].p),mod));
   printf(" %lu %lu %lu %lu %lu %lu %lu %lu",top(q),top(q*X),top(q*D),top(q*c),
          norm(o.trace),top(value),nmod_poly_get_coeff_ui(value.p,degree-2),nmod_poly_get_coeff_ui(value.p,0));
 }else for(int j=0;j<degree;j++)if(full||j==0||j>=degree-2)printf(" %lu",nmod_poly_get_coeff_ui(value.p,j));
 puts("");
}
int main(int argc,char**argv){
 assert(argc>=5&&argc<=7);
 prime=p=strtoul(argv[2],nullptr,10);assert(p>800&&p<(1u<<31)&&n_is_prime(p));m=1;for(int i=0;i<5;i++)m*=2-p*m;m=-m;one=to(1);
 nmod_init(&mod,p);nmod_poly_init(relation,p);nmod_poly_init(rev,p);
 FILE*fp=fopen(argv[1],"r");assert(fp);init(fp);fclose(fp);
 slope=argc>=6?atoi(argv[5]):0;assert(slope==0||slope==2);
 degree=slope?612:324;count=slope?1016:571;
 int good=0;
 for(int i=atoi(argv[3]);i<atoi(argv[4]);i++){try{fibre(i,argc==7?argv[6]:"");good++;}
    catch(const std::domain_error& e){fprintf(stderr,"skip %d %s\n",i,e.what());}}
 fprintf(stderr,"accepted %d in %.3f CPU seconds\n",good,double(clock())/CLOCKS_PER_SEC);
}
