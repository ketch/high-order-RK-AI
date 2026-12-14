#include "tree10.hpp"
#include "series.hpp"
#include "visit10.hpp"
#include <fstream>
static F load(istream& in){
 int n;in>>n; F f;assert(in&&n>0);
 for(int i=0;i<n;i++){
   string a,b;in>>a>>b;
   fmpq_t r;fmpq_init(r);assert(!fmpq_set_str(r,(a+"/"+b).c_str(),10));
   fmpq_poly_set_coeff_fmpq(f.x,i,r);fmpq_clear(r);
 }
 return f;
}
static int q,l;
static PL data(const L& k,const L& X){
 PL v;
 PL kp{1},xp{1};
 for(auto&r:data8){
   L a;
   for(auto z:r){
    while(kp.size()<=z.i)kp.push_back(kp.back()*k);
    while(xp.size()<=z.j)xp.push_back(xp.back()*X);
    a=a+kp[z.i]*xp[z.j]*L(F(z.a)/z.b);
   }
   v.push_back(a);
 }
 return v;
}
static PL fun(PL v,bool test=false){
 L k=v[0],x=v[1],D=v[2],s=v[3],b=v[4],a=v[5],T=a.shift(l);
 PL g=data(k,x),n={0,g[17],g[18],g[19],g[20],g[21],g[22]},r;
 if(l==0){
    PL U(7),M(7);for(int i=1;i<=6;i++)U[i]=n[i].shift(i-1);
    U[0]=dot(A,U);M[0]=T.shift(1)*dot(G,U)+(s-2)*U[0]+dot(B,U);
    for(int j=1;j<=6;j++)M[j]=j*T.shift(1)*U[j-1]+(s-2-j)*U[j];
    if(test){score=0;trace(U,M);}
    for(int j=1;j<=6;j++)r.push_back((j*D*M[j-1].shift(1)-(j+1)*M[j]-b*U[j]).shift(1-j));
    return r;
 }
 if(q==5){r.push_back(n[6]-v[6].shift(1));n[6]=v[6].shift(1);}
 PL U(7),M(7);
 for(int j=1;j<=6;j++)U[j]=n[j].shift(q-j);
 U[0]=dot(A,U);
 M[0]=T.shift(-1)*dot(G,U)+(s-2)*U[0]+dot(B,U);
 for(int j=1;j<=6;j++)M[j]=j*T.shift(-1)*U[j-1]+(s-2-j)*U[j];
 r.push_back(D*M[0]-2*T*U[0]+((6-2*s-b)*n[1]).shift(q));
 r.push_back(2*D*a*U[0]+(2*(D*s-3*(D+T))*n[1]+(12-3*s-b)*n[2]).shift(q-l));
 for(int j=3;j<=6;j++)r.push_back(j*(j-1)*D*T*n[j-2]+j*(D*s-(j+1)*(D+T))*n[j-1]+((j+1)*(j+2-s)-b)*n[j]);
 if(test){
    assert(g[3].o==0&&(g[14]+D*(g[15]+D*g[16])).o==0&&T.known()&&g[22].known());
    cout<<" T "<<T.o<<" n6 "<<g[22].o<<" m "<<1-q<<flush;
    score=6*(1-q);trace(U,M);
 }
 return r;
}
static Table invert(Table a){
 int n=a.size();Table b(n,Poly(n));for(int i=0;i<n;i++)b[i][i]=1;
 for(int i=0;i<n;i++){
    int j=i;while(j<n&&!a[j][i])j++;assert(j<n);swap(a[i],a[j]);swap(b[i],b[j]);
    F y=inverse(a[i][i]);
    for(int j=0;j<n;j++){a[i][j]=a[i][j]*y;b[i][j]=b[i][j]*y;}
    for(int j=0;j<n;j++)if(j!=i){
       F t=a[j][i];for(int k=0;k<n;k++){a[j][k]=a[j][k]-t*a[i][k];b[j][k]=b[j][k]-t*b[i][k];}
    }
 }
 return b;
}
static PL lift(PL v){
 int n=v.size();Table J(n,Poly(n));PL a=fun(v);for(auto&x:a)assert(x.o>0);
 for(int i=0;i<n;i++){
    PL w=v;w[i]=w[i]+L(F(1),1);PL r=fun(w);
    for(int j=0;j<n;j++)J[j][i]=(r[j]-a[j]).at(1);
 }
 Table B=invert(J);
 for(int m=1;m<prec;m++){
    PL r=fun(v);
    for(int j=0;j<n;j++)assert(r[j].o>=m);
    for(int j=0;j<n;j++){F t;for(int i=0;i<n;i++)t=t-B[j][i]*r[i].at(m);v[j]=v[j]+L(t,m);}
 }
 for(auto&x:v)x=x.cut(prec);
 for(auto&r:fun(v))assert(r.o>=prec);return v;
}
int main(int argc,char**argv){
 assert(argc==5);prec=atoi(argv[4]);l=atoi(argv[3]);q=l==6?6:5;
 FILE*fp=fopen(argv[1],"r");assert(fp);
 for(auto&r:data8){int n;assert(fscanf(fp,"%d",&n)==1);while(n--){
    Term v;assert(fscanf(fp,"%d%d%ld%ld",&v.i,&v.j,&v.a,&v.b)==4);r.push_back(v);
 }}
 fclose(fp);
 if(!l){
   rational();fmpq_poly_set_coeff_si(h.x,0,1);fmpq_poly_set_coeff_si(h.x,2,-9);fmpq_poly_set_coeff_si(h.x,3,6);
   F a=gen();PL v={a,1-a,F(1)/2,11,-24,F(1)/2};PL w=lift(v);
   cout<<"s=11";fun(w,true);cout<<endl;return 0;
 }
 ifstream in(argv[2]);h=load(in);PL v;for(int i=0;i<5;i++)v.emplace_back(load(in));
 cout<<"arc "<<h.deg()<<" "<<l<<flush;
 auto g=data(v[0],v[1]);v.emplace_back(0);
 if(q==5)v.emplace_back(l==1?(-A[5]*g[21].at(0))/A[6]:F());
 int i=l==1?1:(q==5?2:1);
 F a=fun(v)[i].at(0);v[5]=1;v[5]=L(-a/(fun(v)[i].at(0)-a));
 PL w=lift(v);fun(w,true);cout<<" elapsed "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
