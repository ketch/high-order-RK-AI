#include "field.hpp"
using Table=vector<Poly>; // rows X^i, columns t^j
static int prec=40,level=0,number=0;
static string key;
struct Arc{
 F k0,scale=1,fac=1;int ram=1,off=0;map<int,F> terms;
};
static void endpoint(Table&,const Arc&);
static void shift_one(Poly&v){
 int n=v.size();while(n&&!v[n-1])n--;if(n<=1)return;
 if(n<18){
    for(int j=n-2;j>=0;j--)for(int i=j;i<n-1;i++)v[i]=v[i]+v[i+1];
    return;
 }
 fmpz_t den,b,c;fmpz_init_set_ui(den,1);fmpz_init(b);fmpz_init_set_ui(c,1);
 for(int i=0;i<n;i++)fmpz_lcm(den,den,v[i].x->den);
 Poly out(n);
 for(int j=0;j<h.deg();j++){
    fmpz_poly_t a;fmpz_poly_init(a);
    for(int i=0;i<n;i++)if(j<=v[i].deg()){
       fmpz_divexact(b,den,v[i].x->den);fmpz_mul(b,b,v[i].x->coeffs+j);fmpz_poly_set_coeff_fmpz(a,i,b);
    }
    fmpz_poly_taylor_shift(a,a,c);
    for(int i=0;i<a->length;i++)fmpq_poly_set_coeff_fmpz(out[i].x,j,a->coeffs+i);
    fmpz_poly_clear(a);
 }
 for(int i=0;i<n;i++)fmpq_poly_scalar_div_fmpz(v[i].x,out[i].x,den);
 fmpz_clear(den);fmpz_clear(b);fmpz_clear(c);
}
static void shift_X(Table&a){
 Poly v(a.size());for(int j=0;j<a[0].size();j++){
   for(int i=0;i<v.size();i++)v[i]=std::move(a[i][j]);
   shift_one(v);
   for(int i=0;i<v.size();i++)a[i][j]=std::move(v[i]);
 }
}
static Table read(const char*path){
 FILE*fp=fopen(path,"r");assert(fp);Table a(325,Poly(421));fmpz_t v;fmpz_init(v);
 for(auto&r:a)for(auto&b:r){assert(fmpz_fread(fp,v)>0);fmpq_poly_set_fmpz(b.x,v);}
 fclose(fp);fmpz_clear(v);return a;
}
static void explore(const Table&a,Arc arc,string path);
// t -> w z^e, X -> y z^n (1+W). The transformed polynomial
// is known up to (but excluding) the first omitted weight.
static void step(const Table&a,Arc arc,string path,int n,int e,int m,const Extension&f){
 int d=f.eq.deg(),r=arc.ram*e,mul=f.mult;
 // Only a lower bound is needed. Restrict to the listed subtrees.
 if(key=="twoX"&&level==1&&mul!=3)return;
 if(key=="zero"){
    if(!level&&!(d==1&&mul==42)&&!(d==2&&mul==6))return;
    if(level==1&&!(d==6&&mul==6)&&!(d==4&&r==3&&mul==1))return;
 }
 if(key=="zeroX"){
    if(level==1&&mul!=24&&mul!=42)return;
    if(level==2&&!(d==4&&mul==6)&&!(r==3&&d==2)&&!(r==5&&d==1))return;
 }
 if(key=="inf"){
    if(level==1&&mul!=42&&!(mul==6&&d==6))return;
    if(level==2&&r!=6&&!(mul==6&&d==4))return;
 }
 if(key=="infX"&&level==1&&mul!=2)return;
 if(key=="oneX"){
    if(level==1&&mul!=10&&mul!=4&&mul!=2)return;
    if(mul==1&&d!=8&&d!=2)return;
    if(mul==1&&d==8&&path.find("m10")!=string::npos)return;
 }
 if(key=="q"&&level==1&&!(mul==2&&d==2)&&!(mul==1&&d==6&&r==2))return;
 F saved=h;h=f.eq;
 int j=0;while(e>1&&(n*j-1)%e)j++;
 F w=power(f.x,-j),y=power(f.x,(1-n*j)/e);
 int R=a.size(),S=a[0].size();
 int M=min(e*S+min(0,n*(R-1))-m,prec+((f.mult==1)?0:(f.mult+10)*2));
 assert(M>0);
 int rows=n>0?min(R,1+(M-1+m)/n):R;
 Table b(rows,Poly(M));
 Poly ww(S),yy(rows);ww[0]=1;yy[0]=1;
 for(int i=1;i<S;i++)ww[i]=ww[i-1]*w;
 for(int i=1;i<rows;i++)yy[i]=yy[i-1]*y;
 for(int i=0;i<rows;i++)for(int l=0;l<S;l++){
   int t=e*l+n*i-m;if(t>=M)break;
   if(!a[i][l])continue;
   assert(t>=0);b[i][t]=change(a[i][l],f.z)*ww[l]*yy[i];
 }
 shift_X(b);assert(!b[0][0]);
 Arc u;u.k0=change(arc.k0,f.z);u.scale=change(arc.scale,f.z)*power(w,arc.ram);
 u.ram=arc.ram*e;u.off=arc.off*e+n;u.fac=change(arc.fac,f.z)*power(w,arc.off)*y;
 for(auto&[i,c]:arc.terms)u.terms[i*e]=change(c,f.z)*power(w,i);
 u.terms[u.off]=u.terms[u.off]+u.fac;
 string s=path+" "+to_string(n)+"/"+to_string(e)+"d"+to_string(h.deg())+"m"+to_string(f.mult);
 if(h.deg()==1){char*p=fmpq_poly_get_str_pretty(f.x.x,"x");s+="("+string(p)+")";flint_free(p);}
 if(f.mult==1){
    assert(b[1][0]);number++;
    cout<<"#"<<number<<" e"<<u.ram<<" "<<s<<flush;
    int savedprec=prec;
    if(key=="oneX")prec=r==1?16:r==2?29:58;
    if(key=="zeroX"&&r==2)prec=13;
    endpoint(b,u);prec=savedprec;
    cout<<endl;
 }else{
    assert(!b[1][0]);level++;explore(b,u,s);level--;
 }
 h=saved;
}
static void explore(const Table&a,Arc arc,string path){
 vector<pair<int,int>> hull;
 for(int i=0;i<a.size();i++){
    int j=0;while(j<a[i].size()&&!a[i][j])j++;if(j==a[i].size())continue;
    while(hull.size()>=2){
       auto[r,s]=hull[hull.size()-2];auto[l,b]=hull.back();
       if((j-s)*(l-r)>(b-s)*(i-r))break;hull.pop_back();
    }
    hull.push_back({i,j});
 }
 for(int l=1;l<hull.size();l++){
   auto[i,j]=hull[l-1];auto[r,s]=hull[l];int g=gcd(j-s,r-i);
   int n=(j-s)/g,e=(r-i)/g,m=n*i+e*j;
   if(n<=0&&level)continue;
   if(!level){
     if(key=="two"&&(n==0||n==1))continue;
     if(key=="zero"&&n!=1)continue;
     if(key=="one"&&n!=-2)continue;
     if(key=="inf"&&n!=-1)continue;
     if(key=="inf"&&e!=1)continue;
   }
   // The omitted tails of every row must lie strictly above this edge.
   assert(e*int(a[0].size())+min(0,n*(int(a.size())-1))>m);
   Poly v;for(int t=0;t<=g;t++)v.push_back(a[i+e*t][j-n*t]);
   if(!level&&key=="inf"){
     F x=F(3)/2;int d=0;
     while(v.size()>1){
        if(!divrem(v,{-x,1}).empty())break;
        v=divrem(v,{-x,1},true);d++;
     }
     assert(d==78);step(a,arc,path,n,e,m,{h,gen(),x,d});continue;
   }
   for(auto&f:factors(v)){
     if(!level&&key=="one"&&f.mult!=2)continue;
     step(a,arc,path,n,e,m,f);
   }
 }
}
static void base(const char*file){
 rational();Arc arc;
 if(key=="q"){fmpq_poly_set_coeff_si(h.x,2,6);fmpq_poly_set_coeff_si(h.x,1,-15);fmpq_poly_set_coeff_si(h.x,0,10);arc.k0=gen();}
 if(key=="one"||key=="oneX")arc.k0=1;
 if(key=="two"||key=="twoX")arc.k0=2;
 Table a=read(file);
 if(key=="inf"||key=="infX")for(auto&v:a)reverse(v.begin(),v.end());
 if(arc.k0){
   arc.scale=arc.k0;Poly p(421);p[0]=1;
   for(int j=1;j<=420;j++)p[j]=p[j-1]*arc.k0;
   for(auto&v:a){for(int j=0;j<=420;j++)v[j]=v[j]*p[j];shift_one(v);}
 }
 if(key=="q"||key.back()=='X'){
    F x=key=="q"?arc.k0:key=="twoX"?F(4):key=="zeroX"?F(5)/4:F(1);
    arc.terms[0]=x;arc.fac=x;F u=1;
    for(auto&v:a){for(auto&b:v)b=b*u;u=u*x;}
    shift_X(a);level=1;
 }
 explore(a,arc,key);
}

