#include "tree.hpp"
#include "series.hpp"
struct Term{int i,j;long a,b;};
static vector<Term> data8[23];
static long A[]={0,54,-675,3300,-7425,7722,-3003};
static long B[]={0,-54,1350,-9900,29700,-38610,18018};
static long G[]={0,1566,-26550,148500,-362340,398970,-162162};
static L dot(long*g,const PL&v){L u;for(int j=1;j<=6;j++)u=u+g[j]*v[j];return u;}
static void trace(const PL&,const PL&);
static int score=0;
static void endpoint(Table&b,const Arc&u){
 PL g;
 for(int j=0;j<b.size()&&j<prec;j++)g.emplace_back(0,b[j].size(),std::move(b[j]));
 L w=simple(g,prec);
 L k=L(u.k0)+L(u.scale,u.ram),X=L(u.fac,u.off)*w;
 if(key=="inf"||key=="infX")k=inv(k);
 for(auto&[i,c]:u.terms)X=X+L(c,i);
 L v[23];map<pair<int,int>,L> cache;
 PL kp{1},xp{1};
 for(int r=0;r<23;r++)for(auto z:data8[r]){
    while(kp.size()<=z.i)kp.push_back(kp.back()*k);
    while(xp.size()<=z.j)xp.push_back(xp.back()*X);
    auto id=make_pair(z.i,z.j);if(!cache.count(id))cache[id]=kp[z.i]*xp[z.j];
    v[r]=v[r]+cache[id]*L(F(z.a)/z.b);
 }
 PL n={0,v[17],v[18],v[19],v[20],v[21],v[22]};
 auto candidates=roots(PL(v,v+4));int hits=0;
 cout<<" D "<<candidates.size()<<flush;
 for(const L&D:candidates){
   auto f=[&](int start,int n=3){return eval(PL(v+start,v+start+n),D);};
   L iv=inv(f(14)),T=f(4)*iv,s=f(7)*iv,be=f(10,4)*iv;
   PL P(7),Q(8);
   P[0]=2*(D*s-3*(D+T))*n[1]+(12-3*s-be)*n[2];
   Q[0]=(6-2*s-be)*n[1];
   for(int j=1;j<=6;j++){
      P[j]=2*D*T*A[j]*n[j];
      Q[j]=Q[j]+((D*(s-2)-2*T)*A[j]+D*B[j])*n[j];
      Q[j+1]=D*T*G[j]*n[j];
   }
   for(const L&c:roots(P,Q)){
      hits++;cout<<" ord D,T,c "<<D.o<<","<<T.o<<","<<c.o<<" len "<<c.end-c.o<<flush;
      PL U(7),M(7);L pow=1;
      for(int j=1;j<=6;j++){pow=pow*c;U[j]=pow*n[j];}
      U[0]=dot(A,U);M[0]=c*T*dot(G,U)+(s-2)*U[0]+dot(B,U);
      for(int j=1;j<=6;j++){
         M[j]=j*c*T*U[j-1]+(s-2-j)*U[j];
         assert(!(j*c*D*M[j-1]-(j+1)*M[j]-be*U[j]).known());
      }
      assert(c.o!=0);
      trace(U,M);
   }
 }
 assert(hits==1);
}
static PL mulv(const PL&a,const vector<PL>&R){
 PL z(R[0].size());for(int j=0;j<z.size();j++)for(int i=0;i<a.size();i++)z[j]=z[j]+a[i]*R[i][j];
 return z;
}
static L det(const vector<PL>&z){return z[0][0]*z[1][1]-z[1][0]*z[0][1];}
static void trace(const PL&U,const PL&M){
 vector<PL> W={U,M},K(4,PL(6));
 for(int i=0;i<2;i++)for(int j=1;j<=6;j++){
    K[i][j-1]=W[i][j];K[i+2][j-1]=j*W[i][j-1];
 }
 vector<int> free={0,1,2,3,4,5},piv;
 for(int i=0;i<4;i++){
   int r=-1,p=-1,o=big;
   for(int l=i;l<4;l++)for(int j:free)if(K[l][j].o<o){r=l;p=j;o=K[l][j].o;}
   assert(r>=0&&K[r][p].known());swap(K[i],K[r]);
   piv.push_back(p);free.erase(find(free.begin(),free.end(),p));
   L t=inv(K[i][p]);
   for(int j:free)K[i][j]=K[i][j]*t;
   for(int l=0;l<4;l++)if(l!=i)for(int j:free)K[l][j]=K[l][j]-K[i][j]*K[l][p];
 }
 vector<PL> R(2,PL(6)),H(2,PL(2)),T=H;
 for(int i=0;i<2;i++){
   PL&r=R[i];r[free[i]]=1;
   for(int j=0;j<4;j++)r[piv[j]]=-K[j][free[i]];
   for(int l=0;l<2;l++){
      auto&v=W[l];H[i][l]=r[0]*dot(G,v);
      for(int j=1;j<=6;j++){
         T[i][l]=T[i][l]+r[j-1]*(j*j)*v[j-1];
         if(j>=2)H[i][l]=H[i][l]+r[j-1]*(j*(j-1))*v[j-2];
      }
   }
 }
 L d=det(H);cout<<" h "<<d.o<<flush;
 vector<PL> adj={{H[1][1],-H[0][1]},{-H[1][0],H[0][0]}},L0=T,S=T;
 for(int i=0;i<2;i++){
   L0[i]=mulv(T[i],adj);PL v=mulv(L0[i],R);
   for(int l=0;l<2;l++){
      int j=free[l];S[i][l]=(j+2)*(d*R[i][j]-(j<5?v[j+1]:L()))-A[j+1]*v[0];
   }
 }
 L tr=mulv(L0[0],S)[0]+mulv(L0[1],S)[1],s=S[0][0]+S[1][1];
 for(int i=0;i<2;i++)for(int j=0;j<2;j++)L0[i][j]=(i==j?tr:L())-s*L0[i][j];
 L num=det(L0);int t=num.o-4*d.o;
 cout<<" num "<<num.o<<" mod "<<num.end<<" tau "<<t<<" count "<<t*h.deg()<<flush;
 assert(d.known()&&num.known()&&t>=0);score+=t*h.deg();
}
int main(int argc,char**argv){
 assert(argc==6);key=argv[3];prec=atoi(argv[4]);int expected=atoi(argv[5]);
 FILE*fp=fopen(argv[2],"r");assert(fp);
 for(auto&r:data8){int n;assert(fscanf(fp,"%d",&n)==1);while(n--){
    Term v;assert(fscanf(fp,"%d%d%ld%ld",&v.i,&v.j,&v.a,&v.b)==4);r.push_back(v);
 }}
 fclose(fp);base(argv[1]);assert(score==expected);cout<<"sum "<<score<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
