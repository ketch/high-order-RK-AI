// Laurent jets. a[0] is the first nonzero term when known,
// all coefficients from end (exclusive precision) onwards are unknown.
static const int big=100000;
struct L{
 int o=big,end=big;Poly a;
 L(long n=0){if(n){a.emplace_back(n);o=0;}}
 L(F x,int j=0){if(x){a.push_back(std::move(x));o=j;}}
 L(int j,int b,Poly v):o(j),end(b),a(std::move(v)){
    int i=0;while(i<a.size()&&!a[i])i++;
    if(i)a.erase(a.begin(),a.begin()+i);o+=i;trim(a);
    if(a.empty())o=end;
 }
 L shift(int n)const{L b(*this);if(b.o<big)b.o+=n;if(b.end<big)b.end+=n;return b;}
 L cut(int b)const{
    b=min(end,b);if(o>=b)return L(b,b,{});
    Poly v(a.begin(),a.begin()+min(int(a.size()),b-o));return L(o,b,std::move(v));
 }
 F at(int i)const{assert(i<end);return i<o||i-o>=a.size()?F():a[i-o];}
 bool known()const{return !a.empty();}
};
static L operator+(const L&a,const L&b){
 if(a.o==big)return b;if(b.o==big)return a;
 int l=min(a.o,b.o),r=min({a.end,b.end,l+prec}),n=min(r,max(a.o+int(a.a.size()),b.o+int(b.a.size())));
 Poly v(n-l);
 for(int i=l;i<n;i++)v[i-l]=a.at(i)+b.at(i);
 return L(l,r,std::move(v));
}
static L operator-(L a){for(auto&v:a.a)v=-v;return a;}
static L operator-(const L&a,const L&b){return a+(-b);}
static L operator*(const L&a,const L&b){
 if(a.o==big||b.o==big)return L();
 int o=a.o+b.o,r=min({a.end-a.o,b.end-b.o,prec});
 if(!r)return L(o,o,{});
 int n=min(r,int(a.a.size()+b.a.size())-1);
 Poly v(n);
 for(int i=0;i<a.a.size()&&i<n;i++)if(a.a[i])
   for(int j=0;j<b.a.size()&&i+j<n;j++)if(b.a[j])v[i+j]=v[i+j]+a.a[i]*b.a[j];
 return L(o,o+r,std::move(v));
}
static L inv(const L&a){
 assert(a.known());int n=min(prec,a.end-a.o);Poly v;
 F b=inverse(a.a[0]);v.push_back(b);
 if(a.a.size()>1)for(int i=1;i<n;i++){
    F x;for(int j=1;j<a.a.size()&&j<=i;j++)x=x+a.a[j]*v[i-j];
    v.push_back(-b*x);
 }
 return L(-a.o,n-a.o,std::move(v));
}
static L operator/(const L&a,const L&b){return a*inv(b);}
using PL=vector<L>;
static L eval(const PL&A,const L&x){L a;for(int i=int(A.size())-1;i>=0;i--)a=a*x+A[i];return a;}
// Solve for the unique root of positive order by keeping a table of
// coefficients of powers. If v is zero to working precision, include it.
static L simple(const PL&A,int len){
 assert(A.size()>1&&A[1].o==0&&A[0].o>0);
 for(int j=0;j<A.size();j++){assert(A[j].o>=0);len=min(len,A[j].end+j);}
 assert(len>0);int r=min(len,int(A.size()));
 if(len==1)return L(1,1,{});
 Table b(r,Poly(len));b[0][0]=1;
 F a=-inverse(A[1].a[0]);
 for(int i=1;i<len;i++){
   F t;
   for(int j=0;j<=i&&j<r;j++){
     if(j>=2)for(int l=1;l<=i-j+1;l++)b[j][i]=b[j][i]+b[1][l]*b[j-1][i-l];
     for(int l=max(0,A[j].o);l<=i-j&&l<A[j].o+A[j].a.size();l++)
         if(b[j][i-l])t=t+b[j][i-l]*A[j].a[l-A[j].o];
   }
   b[1][i]=a*t;
 }
 return L(0,len,std::move(b[1]));
}
static PL translate(const PL&v,F y){
 PL t=v;
 for(int j=int(t.size())-2;j>=0;j--)for(int i=j;i+1<t.size();i++)t[i]=t[i]+L(y)*t[i+1];return t;
}
static PL weight(PL v,int n){
 int l=big;
 for(int i=0;i<v.size();i++){v[i]=v[i].shift(i*n);l=min(l,v[i].o);}
 assert(l<big);
 for(auto&x:v)x=x.shift(-l);
 return v;
}
static Poly initial(const PL&v){
 Poly q;for(auto&x:v){assert(x.end>0);q.push_back(x.at(0));}
 trim(q);assert(!q.empty());return q;
}
static bool diagnostic=false;
static vector<L> roots(const PL&A,const PL&B={},int depth=0){
 // Require visible endpoints. The possible weight of an unknown
 // interior coefficient is tested before excluding any slope.
 assert(A.front().known()&&A.back().known());
 vector<pair<int,int>> hull;
 for(int i=0;i<A.size();i++){
   int j=A[i].o;if(j==big)continue;
   while(hull.size()>=2){
     auto[r,s]=hull[hull.size()-2];auto[l,b]=hull.back();
     if((j-s)*(l-r)>(b-s)*(i-r))break;hull.pop_back();
   }
   hull.push_back({i,j});
 }
 for(auto [i,j]:hull)assert(A[i].known());
 vector<L> result;
 for(int l=1;l<hull.size();l++){
   auto[i,j]=hull[l-1];auto[r,s]=hull[l];
   if((j-s)%(r-i))continue;int n=(j-s)/(r-i);if(depth&&n<=0)continue;
   PL a=weight(A,n),b;Poly f=initial(a);
   if(!B.empty()){b=weight(B,n);f=gcdp(f,initial(b));}
   while(!f.empty()&&!f[0])f.erase(f.begin());
   if(f.size()<2)continue;
   for(auto&g:factors(f)){
      if(g.eq.deg()!=h.deg())continue;
      // A linear factor found via a separating element may be expressed
      // in different coordinates. Recover its root over the old field.
      F y=g.x;
      if(f.size()>2&&h.deg()>1){
        F save=h;int d=h.deg();h=g.eq;
        fmpq_mat_t M,R;fmpq_mat_init(M,d,d+1);fmpq_mat_init(R,d,d+1);
        F v=1;for(int i=0;i<=d;i++){
           if(i==d)v=y;
           for(int j=0;j<d;j++)fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(M,j,i),v.x,j);
           v=v*g.z;
        }
        assert(fmpq_mat_rref(R,M)==d);h=save;y=0;
        for(int j=0;j<d;j++){assert(fmpq_is_one(fmpq_mat_entry(R,j,j)));fmpq_poly_set_coeff_fmpq(y.x,j,fmpq_mat_entry(R,j,d));}
        fmpq_mat_clear(M);fmpq_mat_clear(R);
      }
      F u;for(int j=int(f.size())-1;j>=0;j--)u=u*y+f[j];assert(!u);
      PL c=translate(a,y),d;if(!b.empty())d=translate(b,y);
      if(c[1].o!=0&&!d.empty()&&d[1].o==0)swap(c,d);
      vector<L> sub;
      if(c[1].o==0)sub.push_back(simple(c,prec));
      else sub=roots(c,d,depth+1);
      for(auto&t:sub){
         L x=(L(y)+t).shift(n);
         if(!eval(A,x).known()&&(B.empty()||!eval(B,x).known()))result.push_back(x);
      }
   }
 }
 return result;
}

