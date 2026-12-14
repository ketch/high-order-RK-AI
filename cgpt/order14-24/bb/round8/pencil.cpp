// Polynomial interpolation basis for [A|B] on [F; -tau F].
// The generated header inserts capture() after all sample.cpp checks.
#include <flint/nmod_mat.h>
#include <numeric>
#include <map>
#include <memory>
#include <string>
struct E;
static void capture(const E&,const E&,const E&);
#include "pencil_sampler.hpp"
#ifndef LAYERS
#define LAYERS 2
#endif
#ifdef APPLE_BLAS
#define relation macos_relation
#include <Accelerate/Accelerate.h>
#undef relation
#elif defined(USE_CBLAS)
#include <cblas.h>
#endif
constexpr int N=324,J=LAYERS*N,H=J-N;
struct Mat{
 nmod_mat_t a;
 Mat(int n=J,int r=J){nmod_mat_init(a,n,r,prime);}
 Mat(const Mat&)=delete;
 Mat(Mat&&b)noexcept{nmod_mat_init(a,0,0,prime);nmod_mat_swap(a,b.a);}
 ~Mat(){nmod_mat_clear(a);}
 ulong&operator()(int i,int j){return nmod_mat_entry(a,i,j);}
};
static Mat* values;
static int variant=0;
static void capture(const E&D,const E&c,const E&tau){
 E X;nmod_poly_set_coeff_ui(X.p,1,1);
 // column index i is the coordinate of X^i in the residue algebra.
 Mat V(N,N);int l=0;
 int a=variant==0?18:variant==1?27:variant==2?36:324;
 int b=variant==3?1:3;
 E h(1);
 for(int u=0;u<N/(a*b);u++,h=h*c){
    E g=h;
    for(int j=0;j<b;j++,g=g*D){
       E y=g,z=(E()-tau)*g;
       for(int i=0;i<a;i++,l++){
          for(int q=0;q<N;q++){
            (*values)(l,q)=V(l,q)=nmod_poly_get_coeff_ui(y.p,q);
            (*values)(l+N,q)=nmod_poly_get_coeff_ui(z.p,q);
          }
          if(LAYERS>2){
             E zz=z;
             for(int v=2;v<LAYERS;v++){
                zz=(E()-tau)*zz;
                for(int q=0;q<N;q++)(*values)(l+v*N,q)=nmod_poly_get_coeff_ui(zz.p,q);
             }
          }
          y=y*X;z=z*X;
       }
    }
 }
 assert(l==N);
 if(nmod_mat_rank(V.a)!=N)throw std::domain_error("dependent F");
}
static vector<Mat> R;
static int deg[J]={};
static vector<int> sorted(){
 vector<int> o(J);std::iota(o.begin(),o.end(),0);
 std::stable_sort(o.begin(),o.end(),[](int i,int j){return deg[i]<deg[j];});return o;
}
static void product(Mat&C,Mat&A,Mat&B){
#if defined(APPLE_BLAS) || defined(USE_CBLAS)
 int n=A.a->r,r=A.a->c,s=B.a->c;
 if(double(prime)*double(prime)*r<9.e15){
   static vector<double>X,Y,Z;X.resize(n*r);Y.resize(r*s);Z.resize(n*s);
   for(int i=0;i<n;i++)for(int j=0;j<r;j++)X[i*r+j]=A(i,j);
   for(int i=0;i<r;i++)for(int j=0;j<s;j++)Y[i*s+j]=B(i,j);
   cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,n,s,r,1,X.data(),r,Y.data(),s,0,Z.data(),s);
   for(int i=0;i<n;i++)for(int j=0;j<s;j++)C(i,j)=nmod_set_ui(ulong(Z[i*s+j]),mod);
   return;
 }
#endif
 nmod_mat_mul(C.a,A.a,B.a);
}
static void evaluate(Mat&B,ulong x){
 if(prime<10000000){
    nmod_mat_zero(B.a);ulong y=1;
    for(int e=0;e<R.size();e++){
       for(int i=0;i<J;i++)if(deg[i]>=e)
         for(int j=0;j<J;j++)B(i,j)+=y*R[e](i,j);
       y=nmod_mul(y,x,mod);
    }
    for(int i=0;i<J;i++)for(int j=0;j<J;j++)B(i,j)=nmod_set_ui(B(i,j),mod);
    return;
 }
 nmod_mat_zero(B.a);
 for(int e=R.size()-1;e>=0;e--)for(int i=0;i<J;i++)if(deg[i]>=e)
   for(int j=0;j<J;j++)B(i,j)=nmod_addmul(R[e](i,j),B(i,j),x,mod);
}
static void step(ulong k){
 Mat B,res(J,N),Z(N,J);evaluate(B,k);
 product(res,B,*values);
 auto o=sorted();
 for(int j=0;j<J;j++)for(int i=0;i<N;i++)Z(i,j)=res(o[j],i);
 assert(nmod_mat_rref(Z.a)==N);
 vector<int> piv,other;
 Mat M(H,N);
 for(int j=0;j<J;j++){
   if(piv.size()<N&&Z(piv.size(),j)){
      assert(Z(piv.size(),j)==1);piv.push_back(o[j]);
   }else{
      for(int q=0;q<N;q++)M(other.size(),q)=Z(q,j);
      other.push_back(o[j]);
   }
 }
 assert(piv.size()==N&&other.size()==H);
 Mat sel(N,J),tmp(H,J);
 for(int e=int(R.size())-1;e>=0;e--){
   for(int i=0;i<N;i++)for(int j=0;j<J;j++)sel(i,j)=R[e](piv[i],j);
   product(tmp,M,sel);
   for(int i=0;i<H;i++)for(int j=0;j<J;j++){
      auto&v=R[e](other[i],j);v=nmod_sub(v,tmp(i,j),mod);
   }
 }
 if(deg[piv.back()]+1==R.size())R.emplace_back();
 for(int i:piv){
   deg[i]++;
   for(int e=deg[i];e>=0;e--)for(int j=0;j<J;j++)
      R[e](i,j)=nmod_sub(e?R[e-1](i,j):0,nmod_mul(k,R[e](i,j),mod),mod);
 }
}
static void audit(int n){
 // Identity of leading positions gives the predictable-degree property.
 long s=0;std::map<int,int>hist;
 for(int i=0;i<J;i++){
    s+=deg[i];hist[deg[i]]++;
    for(int j=i;j<J;j++)assert(R[deg[i]](i,j)==(i==j));
 }
 assert(s==long(n)*N);
 printf("%d samples, degree:rows",n);
 for(auto t:hist)printf(" %d:%d",t.first,t.second);
 for(int e:{45,46}){int nullity=0;for(int d:deg)nullity+=std::max(0,1+e-d);printf(" null%d=%d",e,nullity);}
 auto o=sorted();int a=0;for(int i=0;i<H;i++)a+=deg[o[i]];
 int lower=0;
 for(int j=0;j<J;j++){
    int e=deg[j],v=H*e;
    for(int d:deg)v-=std::max(0,e-d);
    lower=std::max(lower,v);
 }
 assert(a==lower);
 printf(" lower=%d cpu=%.2f\n",a,double(clock())/CLOCKS_PER_SEC);fflush(stdout);
}
static bool check(ulong x,bool fit){
 Mat B,Z(J,N),L(H,J);evaluate(B,x);nmod_mat_mul(Z.a,B.a,values->a);
 if(fit){assert(nmod_mat_is_zero(Z.a));return true;}
 auto o=sorted();
 for(int i=0;i<H;i++){
    for(int j=0;j<N;j++)if(Z(o[i],j))return false;
    for(int j=0;j<J;j++)L(i,j)=B(o[i],j);
 }
 if(nmod_mat_rank(L.a)!=H)return false;
 // Control. Adding 1 to the constant coefficient for F_0 breaks row 0.
 assert((*values)(0,0)==1&&!Z(o[0],0));return true;
}
// Canonical rows for cross-prime comparison. For e in {53,54},
// project the degree <= e relations to their 31 or 355 pivot coordinates.
// This change has determinant one after ordering by degree and position.
static void canonical(){
 auto o=sorted();assert(H==N&&deg[o[N-1]]==54&&deg[o[0]]==53&&deg[o[N]]>54);
 for(int e:{53,54}){
   vector<std::pair<int,int>> pairs;
   vector<int> keep;
   for(int i=0;i<N;i++){
      int r=o[i];
      for(int u=0;u<=e-deg[r];u++){
         if(!u&&deg[r]==e)keep.push_back(pairs.size());
         pairs.push_back({r,u});
      }
   }
   int l=pairs.size();assert(l==(e==53?31:355));
   Mat P(l,l),Q(l,l),U(keep.size(),l),V(l,J),Z(keep.size(),J);
   auto coeff=[](int j,int i,int e)->ulong{return e<0||e>deg[i]?0:R[e](i,j);};
   for(int i=0;i<l;i++)for(int j=0;j<l;j++){
      auto [a,u]=pairs[i];auto [b,v]=pairs[j];P(i,j)=coeff(b,a,deg[b]+v-u);
   }
   assert(nmod_mat_inv(Q.a,P.a));
   for(int i=0;i<keep.size();i++)for(int j=0;j<l;j++)U(i,j)=Q(keep[i],j);
   for(int b=0;b<=e;b++){
      for(int i=0;i<l;i++){
         auto [a,u]=pairs[i];for(int j=0;j<J;j++)V(i,j)=coeff(j,a,b-u);
      }
      product(Z,U,V);
      for(int i=0;i<keep.size();i++)for(int j=0;j<J;j++)R[b](pairs[keep[i]].first,j)=Z(i,j);
   }
 }
 for(int i=0;i<H;i++)for(int j=0;j<H;j++)
    for(int e=deg[o[j]];e<=deg[o[i]];e++)assert(R[e](o[i],o[j])==ulong(i==j));
}
int main(int argc,char**argv){
 assert(argc==6);
 prime=p=strtoul(argv[2],nullptr,10);assert(p>1000&&p<(1u<<31)&&n_is_prime(p));
 m=1;for(int i=0;i<5;i++)m*=2-p*m;m=-m;one=to(1);
 nmod_init(&mod,p);nmod_poly_init(relation,p);nmod_poly_init(rev,p);
 FILE*fp=fopen(argv[1],"r");assert(fp);init(fp);fclose(fp);
 slope=0;degree=N;count=571;variant=atoi(argv[3]);assert(variant>=0&&variant<=3);
 int n=atoi(argv[4]);assert(n>=1&&n<=300);
 Mat V(J,N);values=&V;
 R.emplace_back();nmod_mat_one(R[0].a);
 vector<int> used;int held=0;bool passed=true;
 for(int k=3;k<int(p)&&k<n+105;k++){
   try{fibre(k,"pencil");}
   catch(const std::domain_error&e){fprintf(stderr,"skip %d %s\n",k,e.what());continue;}
   if(used.size()<n){
      used.push_back(k);step(k);
      if(used.size()%5==0||used.size()==n||used.size()==1)audit(used.size());
   }else{
      passed=check(k,false)&&passed;if(++held==4)break;
   }
 }
 assert(held==4);
 for(int k:{used.front(),used.back()}){fibre(k,"pencil");check(k,true);}
 printf("training controls pass, first relation rows on four held-out fibres: %s\n",passed?"pass":"fail");
 if(!passed||!strcmp(argv[5],"-"))return 0;
 if(LAYERS==2&&variant==0){
    canonical();
    for(int k:{used.front(),used.back()}){fibre(k,"pencil");check(k,true);}
    printf("canonical rows pass training controls\n");
 }
 fp=fopen(argv[5],"w");assert(fp);
 fprintf(fp,"%u %d %d %d\n",p,variant,n,LAYERS);
 for(int k:used)fprintf(fp,"%d ",k);fprintf(fp,"\n");
 auto o=sorted();
 for(int r=0;r<H;r++){
    int i=o[r];fprintf(fp,"%d %d\n",i,deg[i]);
    for(int e=0;e<=deg[i];e++)for(int j=0;j<J;j++)fprintf(fp,"%lu%c",R[e](i,j),j+1==J?'\n':' ');
 }
 assert(!fclose(fp));
}

