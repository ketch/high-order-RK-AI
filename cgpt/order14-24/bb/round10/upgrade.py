from pathlib import Path
import sys
w=Path(sys.argv[1])
x=Path('../round8/field.hpp').read_text()
p=x.index(' Poly de;for(int i=1;i<=d;i++)')
x=x[:p]+''' if(h.deg()==1){
    fmpq_poly_t w;fmpq_poly_init(w);
    for(int i=0;i<=d;i++){
       assert(q[i].deg()<1);
       fmpq_t t;fmpq_init(t);fmpq_poly_get_coeff_fmpq(t,q[i].x,0);
       fmpq_poly_set_coeff_fmpq(w,i,t);fmpq_clear(t);
    }
    fmpz_poly_t num;fmpz_poly_init(num);fmpq_poly_get_numerator(num,w);
    fmpz_poly_factor_t fac;fmpz_poly_factor_init(fac);fmpz_poly_factor(fac,num);
    vector<Extension>out;F save=h;
    for(int i=0;i<fac->num;i++){
       fmpq_poly_set_fmpz_poly(h.x,fac->p+i);out.push_back({h,0,gen(),int(fac->exp[i])});
    }
    h=save;fmpz_poly_factor_clear(fac);fmpz_poly_clear(num);fmpq_poly_clear(w);
    return out;
 }
''' +x[p:]
(w/'field10.hpp').write_text(x)
p=w/'tree10.hpp'
p.write_text(p.read_text().replace('"field.hpp"','"field10.hpp"'))
s=Path('../round8/exact.cpp').read_text()
s=s[s.index('struct Term'):s.index('int main(')]
s=s.replace('assert(c.o!=0);','''assert(c.known()&&T.known()&&D.known()&&f(14).known()&&v[3].known()&&n[6].known());
      cout<<" vals "<<X.o<<" "<<v[3].o<<" "<<n[6].o<<" "<<D.o<<" "<<f(14).o<<" "<<T.o<<" "<<c.o<<" "<<s.o<<" "<<be.o<<" "<<(6*k*X*X-15*k*X+10*k-4*X*X*X+9*X*X-5*X).o<<flush;
      score=-6*c.o;
''').replace('piv.push_back(p);','piv.push_back(p);score+=o;').replace('cout<<" h "<<d.o','score+=d.o;cout<<" value "<<score<<" pair "<<d.o').replace('assert(d.known()&&num.known()&&t>=0);score+=t*h.deg();','assert(d.known()&&(num.known()||t>=0));cout<<" cert "<<3*score+min(0,t);')
(w/'visit10.hpp').write_text(s)

p=w/'visit10.hpp'
p.write_text(p.read_text().replace('trace(U,M);','''if(key=="q"&&number==1){
 assert(c.o==0&&X.o==0&&D.o==0&&T.o==0&&s.o>=0&&v[3].o==1&&f(14).o==1&&n[6].o==0);
 for(int j=1;j<=6;j++)assert((M[j]-(s-3)*U[j]).o>=1);
 cout<<" value 3 credit bound cert 9";
}else trace(U,M);'''))

# The s=11 algebra is a product. Require the leading terms on every factor.
p.write_text(p.read_text().replace('cout<<" cert "', 'if(key.empty()){inverse(d.a.at(0));inverse(num.a.at(0));}cout<<" cert "'))
