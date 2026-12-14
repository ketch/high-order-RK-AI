#include "tree10.hpp"
#include "series.hpp"
#include "visit10.hpp"
int main(int argc,char**argv){
 assert(argc==7);
 key=argv[3];prec=atoi(argv[4]);lo=atoi(argv[5]);hi=atoi(argv[6]);
 FILE*fp=fopen(argv[2],"r");assert(fp);
 for(auto&r:data8){int n;assert(fscanf(fp,"%d",&n)==1);while(n--){
    Term v;assert(fscanf(fp,"%d%d%ld%ld",&v.i,&v.j,&v.a,&v.b)==4);r.push_back(v);
 }}
 fclose(fp);base(argv[1]);cout<<"done "<<key<<" "<<number<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
