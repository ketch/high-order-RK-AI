/* Exact truncated power series over Q or the number field of a Newton edge. */
#include <flint/fmpq_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include <flint/fmpz_poly.h>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using std::vector;
static gr_ctx_t K;
static long prec;
static void ok(int status){if(status){fprintf(stderr,"FLINT status %d\n",status);abort();}}
struct S {
 gr_poly_t a;
 S(long n=0){gr_poly_init(a,K);if(n)ok(gr_poly_set_si(a,n,K));}
 S(const S& o){gr_poly_init(a,K);ok(gr_poly_set(a,o.a,K));}
 S(S&& o) noexcept {gr_poly_init(a,K);gr_poly_swap(a,o.a,K);}
 S& operator=(S o){gr_poly_swap(a,o.a,K);return *this;}
 ~S(){gr_poly_clear(a,K);}
 long val() const {for(long i=0;i<a->length&&i<prec;i++)if(gr_is_zero(gr_poly_coeff_srcptr(a,i,K),K)==T_FALSE)return i;return prec;}
};
S operator+(const S& u,const S& v){S z;ok(gr_poly_add(z.a,u.a,v.a,K));return z;}
S operator-(const S& u,const S& v){S z;ok(gr_poly_sub(z.a,u.a,v.a,K));return z;}
S operator*(const S& u,const S& v){S z;ok(gr_poly_mullow(z.a,u.a,v.a,prec,K));return z;}
S operator*(long u,const S& v){S z;ok(gr_poly_mul_si(z.a,v.a,u,K));return z;}
S divunit(const S& u,const S& v){assert(v.val()==0);S z;ok(gr_poly_div_series(z.a,u.a,v.a,prec,K));return z;}
S shifted(const S& u,long k){S z;ok(gr_poly_shift_right(z.a,u.a,k,K));return z;}
/* The quotient is used only multiplied by an entry of valuation at least k. */
S divide(const S& u,const S& v){long k=v.val();assert(k<prec&&u.val()>=k);return divunit(shifted(u,k),shifted(v,k));}
S scalar(const S& u,long n,long d){fmpq_t q;fmpq_init(q);fmpq_set_si(q,n,d);S z;ok(gr_poly_mul_fmpq(z.a,u.a,q,K));fmpq_clear(q);return z;}
S readpoly(FILE* fp){int n;assert(fscanf(fp,"%d",&n)==1);fmpz_poly_t a;fmpz_poly_init(a);fmpz_t z;fmpz_init(z);
 for(int i=0;i<n;i++){assert(fmpz_fread(fp,z)>0);if(i<prec)fmpz_poly_set_coeff_fmpz(a,i,z);}
 S s;ok(gr_poly_set_fmpz_poly(s.a,a,K));fmpz_clear(z);fmpz_poly_clear(a);return s;}
S eval(const vector<S>& P,const S& x){S a;for(int i=(int)P.size()-1;i>=0;i--)a=a*x+P[i];ok(gr_poly_truncate(a.a,a.a,prec,K));return a;}
vector<S> difference(const vector<S>& y){vector<S> r;for(size_t i=1;i<y.size();i++)r.push_back(y[i]-y[i-1]);return r;}
vector<S> interp(vector<S> y){vector<S> z(y.size()),term={S(1)};
 for(int k=0;!y.empty();k++){
  for(int i=0;i<=k;i++)z[i]=z[i]+term[i]*y[0];
  term.push_back(S(0));for(int i=k+1;i>=0;i--)term[i]=scalar((i?term[i-1]:S(0))-k*term[i],1,k+1);
  y=difference(y);
 }return z;}
using Mat=vector<vector<S>>;
long fact(int j){long v=1;for(int i=2;i<=j;i++)v*=i;return v;}
/* Smith valuations with all elementary divisors clipped at the working precision. */
long orderdet(Mat a, bool &exact){
 long sum=0;int n=a.size();exact=true;
 for(int j=0;j<n;j++){
  int r=j,k=j;long v=prec;
  for(int i=j;i<n;i++)for(int l=j;l<n;l++)if(a[i][l].val()<v){v=a[i][l].val();r=i;k=l;}
  if(v==prec){exact=false;return sum+(n-j)*prec;}
  sum+=v;
  if(r!=j)std::swap(a[r],a[j]);
  if(k!=j)for(auto& row:a)std::swap(row[k],row[j]);
  for(int i=j+1;i<n;i++)if(a[i][j].val()!=prec){
   S q=divide(a[i][j],a[j][j]);for(int l=j+1;l<n;l++)a[i][l]=a[i][l]-q*a[j][l];
  }
 }return sum;
}
static long orders[3];static bool exacts[3];
S d3(const vector<S>& a,const vector<S>& b,const vector<S>& c){return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
vector<S> cofs(const vector<S>& h){vector<S> p;for(int k=0;k<4;k++){Mat m(3);for(int i=0;i<3;i++)for(int j=0;j<4;j++)if(k!=j)m[i].push_back(h[i+j]);p.push_back((k%2?-1:1)*d3(m[0],m[1],m[2]));}return p;}
Mat syl(const vector<S>& f,const vector<S>& g){int m=f.size()-1,n=g.size()-1;Mat a(m+n,vector<S>(m+n));
 for(int j=0;j<n;j++)for(int i=0;i<=m;i++)a[j][j+i]=f[m-i];
 for(int j=0;j<m;j++)for(int i=0;i<=n;i++)a[n+j][j+i]=g[n-i];return a;}
vector<S> moment(const vector<S>& f,const S& node){vector<S> s(7);for(int i=1;i<=7;i++)for(int j=1;j<=5;j++){
 S v=scalar(f[j-1],fact(i)*fact(j),fact(i+j+1));
 s[i-1]=s[i-1]+scalar(v,j+1,i+j+2)-v*node;
 }return s;}
long quartic(const vector<S>& f,const vector<S>& S0){vector<S> l;for(int i=0;i<5;i++)l.push_back(scalar(S0[i+2],1,(i+2)*(i+3)));
 S n;for(int i=0;i<4;i++)n=n-f[i]*l[i+1];
 S last;for(int i=0;i<3;i++)last=last-f[i]*l[i+2];last=f[4]*last-f[3]*n;
 Mat a(4,vector<S>(4));vector<S> edge={f[4]*l[3],f[4]*l[4],n};
 for(int i=0;i<3;i++){for(int j=0;j<3;j++)a[i][j]=l[i+j];a[i][3]=a[3][i]=edge[i];}a[3][3]=last;bool full;return orderdet(a,full);}
void parts(const vector<S>& s){vector<S> a,b,d,e;
 for(int x=0;x<13;x++){
  vector<S> h;for(int i=0;i<6;i++)h.push_back(s[i+1]-x*s[i]);
  auto p=cofs(h);
  auto dot=[&](const vector<S>& t,int l,int j){S v;for(int i=0;i<4;i++)v=v+scalar(p[i]*t[i+l+j-1],fact(i+l),fact(i+l+j));return v;};
  S D=2*dot(s,2,2),E=dot(s,1,2);
  if(x<4){d.push_back(D);e.push_back(E);}
  if(x<8)a.push_back(D*dot(h,1,1)-2*E*dot(h,2,1));
  b.push_back(((p[3]*D+p[2]*E)*D+p[1]*E*E)*D+p[0]*E*E*E);
 }
 Mat j4(4,vector<S>(4));for(int i=0;i<4;i++)for(int j=0;j<4;j++)j4[i][j]=s[i+j];
 auto A=syl(interp(a),interp(b)),D=syl(interp(d),interp(e));
 orders[0]=orderdet(A,exacts[0]);orders[1]=orderdet(D,exacts[1]);orders[2]=orderdet(j4,exacts[2]);

}
// Endpoint coordinates in the number field of the terminal edge.
void print_limit(const char *name,const vector<S>& shape){
 printf(" %s=(",name);
 for(size_t i=0;i<shape.size();i++){
  if(i)printf(",");
  if(!shape[i].a->length){printf("0");continue;}
  char *value=nullptr;
  ok(gr_get_str(&value,gr_poly_coeff_srcptr(shape[i].a,0,K),K));
  printf("%s",value);flint_free(value);
 }
 printf(")");
}
int main(int argc,char**argv){
 assert(argc==3);FILE* fp=fopen(argv[1],"r");assert(fp);
 int deg,e,maxlen;assert(fscanf(fp,"%d",&deg)==1);
 fmpz_poly_t l;fmpz_poly_init(l);fmpz_t z;fmpz_init(z);
 for(int i=0;i<=deg;i++){assert(fmpz_fread(fp,z)>0);fmpz_poly_set_coeff_fmpz(l,i,z);}
 long len=atol(argv[2]);prec=len;
 if(deg==1){gr_ctx_init_fmpq(K);}else gr_ctx_init_nf_fmpz_poly(K,l);
 {
 S root;
 if(deg==1){fmpq_t q;fmpq_init(q);fmpq_set_fmpz_frac(q,l->coeffs,l->coeffs+1);fmpq_neg(q,q);ok(gr_poly_set_fmpq(root.a,q,K));fmpq_clear(q);}
 else{gr_ptr a=gr_heap_init(K);ok(gr_gen(a,K));ok(gr_poly_set_scalar(root.a,a,K));gr_heap_clear(a,K);}
 assert(fscanf(fp,"%d%d",&maxlen,&e)==2);
 S hg=readpoly(fp);
 vector<vector<S>> polys(12);for(auto& row:polys){int n,v;assert(fscanf(fp,"%d%d",&n,&v)==2&&len<=maxlen-v);for(int j=0;j<n;j++)row.push_back(readpoly(fp));}
 fclose(fp);
 auto& P=polys[0];vector<S> dr;for(int i=1;i<P.size();i++)dr.push_back(i*P[i]);
 prec=1;assert(eval(P,root).val()==1&&eval(dr,root).val()==0);
 while(prec<len){prec=std::min(2*prec,len);root=root-divunit(eval(P,root),eval(dr,root));}
 assert(eval(P,root).val()==len);
 S py=eval(polys[1],root);assert(py.val()==0&&hg.val()==0);
 vector<S> f,g;for(int i=0;i<5;i++){f.push_back(divunit(eval(polys[2+i],root),py));g.push_back(divunit(eval(polys[7+i],root),py*hg));}
 S w;ok(gr_poly_set_coeff_ui(w.a,e,1,K));auto L=moment(g,S(1)-w),R=moment(f,w);
 long qord=quartic(f,L);printf("Q>=%ld ",qord);fflush(stdout);
 for(auto* s:{&L,&R}){
  parts(*s);
  // The reduced invariant is polynomial. If a denominator order is only
  // bounded below, fall back to its unconditional nonnegative order.
  long lower=exacts[1]&&exacts[2]?std::max(0L,orders[0]-3*orders[1]-15*orders[2]):0;
  printf("I>=%ld [%ld %ld %ld; exact %d%d%d] ",lower,orders[0],orders[1],orders[2],exacts[0],exacts[1],exacts[2]);
 }
 print_limit("f(0)",f);print_limit("g(0)",g);puts("");
 }
 gr_ctx_clear(K);fmpz_clear(z);fmpz_poly_clear(l);
}
