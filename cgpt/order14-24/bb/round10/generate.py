"""Reuse Newton transformations and Laurent arithmetic from round eight."""
from pathlib import Path
import sys
w=Path(sys.argv[1])
def cut(s,a,b,new=''):
    i=s.index(a);j=s.index(b,i)
    return s[:i]+new+s[j:]
s=Path('../round8/tree.hpp').read_text()
s=cut(s,' // Only a lower',' F saved=', ''' if(mul==1){
    ++number;
    cout<<key<<" "<<number<<" "<<d<<" "<<r<<" "<<path<<" "<<n<<"/"<<e<<"d"<<d<<"m1";
    if(number<lo||number>hi){cout<<endl;return;}
    cout<<flush;
 }
''')
s=cut(s,'    assert(b[1][0]);number++','    cout<<endl;', '''    assert(b[1][0]);endpoint(b,u);
''')
s=cut(s,'   if(!level){','   // The omitted tails', '''   if(!level&&n==0)continue;
''')
s=cut(s,'   if(!level&&key=="inf"){','     step(a,arc,path,n,e,m,f);','''   for(auto&f:factors(v)){
''')
s=cut(s,' if(key=="q"){',' Table a=read', ''' F x;
 auto root=[&](vector<long> t){fmpq_poly_zero(h.x);for(int i=0;i<t.size();i++)fmpq_poly_set_coeff_si(h.x,i,t[i]);arc.k0=gen();};
 if(key=="v"){root({300,-700,627,-254,40});}
 if(key=="z"){root({3850,-18325,27814,-17583,4050});}
 if(key=="q"){root({10,-15,6});x=arc.k0;}
 if(key=="r"){root({15,-23,9});x=5-3*arc.k0;}
 if(key=="j"){root({-3,25,-39,18});x=F(1)/2;}
 if(key=="p35"){root({-6,-7,6});x=5*arc.k0/3;}
 if(key=="p45"){root({-13,-11,-23,22});x=(11*arc.k0-1)/7;}
 if(key=="p46"){root({-17,-17,18});x=(9*arc.k0-1)/6;}
 if(key=="p36"){arc.k0=F(5)/3;x=F(5)/2;}
 if(key=="a")arc.k0=F(5)/6;
 if(key=="b"||key=="bX")arc.k0=F(3)/2;
 if(key=="g")arc.k0=F(5)/3;
 if(key=="bX")x=2;
 if(key=="one"||key=="oneX")arc.k0=1;
 if(key=="two"||key=="twoX")arc.k0=2;
 if(key=="zeroX")x=F(5)/4;
 if(key=="twoX")x=4;
 if(key=="oneX"||key=="infX"||key=="z1")x=1;
 if(key=="z2")x=F(9)/4;
 if(key=="z3")x=F(-11)/9;
''')
s=cut(s,' if(key=="q"||key.back()', '    arc.terms[0]', ' if(x){\n')
(w/'tree10.hpp').write_text('static int lo,hi;\n'+s)

