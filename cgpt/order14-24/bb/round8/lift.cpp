// Stripe cache and rational reconstruction. Work on one row per process.
// Residues are native-endian uint32_t. Never accept stabilization as proof.
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/ulong_extras.h>
#include <vector>
#include <set>
#include <string>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cassert>
using std::vector;
using std::string;
using U=uint32_t;
constexpr int M=324,W=648;
constexpr U magic=0x526b3801;
static int width(int i){return (i<31?54:55)*W;}
static bool synthetic=false;
static void pack(const char*in,const char*out){
 FILE*fp=fopen(in,"r");assert(fp);
 int p,var,n,l;assert(fscanf(fp,"%d%d%d%d",&p,&var,&n,&l)==4&&p>1000&&n_is_prime(p)&&!var&&n==112&&l==2);
 for(int i=0,k;i<n;i++)assert(fscanf(fp,"%d",&k)==1);
 vector<U> header={magic,U(p)},buf(55*W);std::set<int> s;
 FILE*op=fopen(out,"wb");assert(op);
 assert(fseek(op,(M+2)*sizeof(U),SEEK_SET)==0);
 for(int i=0;i<M;i++){
    int pos,d;assert(fscanf(fp,"%d%d",&pos,&d)==2&&pos>=0&&pos<W&&d==(i<31?53:54)&&s.insert(pos).second);
    header.push_back(pos);
    for(int j=0;j<width(i);j++)assert(fscanf(fp,"%u",&buf[j])==1&&buf[j]<U(p));
    assert(buf[d*W+pos]==1);
    assert(fwrite(buf.data(),sizeof(U),width(i),op)==width(i));
 }
 int a;assert(fscanf(fp,"%d",&a)==EOF);fclose(fp);
 rewind(op);assert(fwrite(header.data(),sizeof(U),header.size(),op)==header.size());assert(fclose(op)==0);
}
static int lift(vector<ulong> p,const vector<U>&c,int width,int hold,FILE*out){
 int n=p.size()-hold;assert(n>=2&&hold>=1&&c.size()==p.size()*width);
 fmpz_comb_t comb;fmpz_comb_temp_t temp;
 fmpz_comb_init(comb,p.data(),n);fmpz_comb_temp_init(temp,comb);
 fmpz_t mod,D,x,a,b,g;fmpz_init(mod);fmpz_init(D);fmpz_init(x);fmpz_init(a);fmpz_init(b);fmpz_init(g);
 fmpz_one(mod);fmpz_one(D);
 vector<ulong> r(n),den(p.size(),1);
 for(int i=0;i<n;i++)fmpz_mul_ui(mod,mod,p[i]);
 auto get=[&](int i,int j)->ulong{return c[size_t(i)*width+j];};
 auto check=[&](int j,const fmpz_t u,const fmpz_t v){
    for(int i=n;i<p.size();i++){
       ulong z=fmpz_fdiv_ui(v,p[i]);if(!z||z*get(i,j)%p[i]!=fmpz_fdiv_ui(u,p[i]))return false;
    }
    return true;
 };
 int status=0,extensions=0;
 for(int pass=0;pass<2&&!status;pass++)for(int j=0;j<width;j++){
    for(int i=0;i<n;i++)r[i]=den[i]*get(i,j)%p[i];
    fmpz_multi_CRT_ui(x,r.data(),comb,temp,1);
    if(2*fmpz_bits(x)+2>=fmpz_bits(mod)||!check(j,x,D)){
       if(pass){status=2;break;}
       for(int i=0;i<n;i++)r[i]=get(i,j);
       fmpz_multi_CRT_ui(x,r.data(),comb,temp,0);
       if(!_fmpq_reconstruct_fmpz(a,b,x,mod)||!check(j,a,b)){
          fprintf(stderr,"no stable reconstruction at coefficient %d\n",j);status=2;break;
       }
       fmpz_lcm(D,D,b);extensions++;
       if(2*fmpz_bits(D)+2>=fmpz_bits(mod)){status=2;break;}
       for(int i=0;i<p.size();i++){den[i]=fmpz_fdiv_ui(D,p[i]);assert(den[i]);}
    }
    if(pass){
       fmpz_gcd(g,g,x);
       if(synthetic){assert(fmpz_equal_ui(D,77));assert(fmpz_equal_si(x,(j-4)*(j%2?11:7)));}
       if(out){fmpz_fprint(out,x);fputc((j+1)%W?' ':'\n',out);}
    }
 }
 if(!status){
   if(!synthetic)assert(fmpz_is_one(g));
   fprintf(stderr,"%d slots, training bits %ld, common denominator bits %ld, %d extensions, %d held out\n",
           width,long(fmpz_bits(mod)),long(fmpz_bits(D)),extensions,hold);
 }
 fmpz_clear(mod);fmpz_clear(D);fmpz_clear(x);fmpz_clear(a);fmpz_clear(b);fmpz_clear(g);
 fmpz_comb_temp_clear(temp);fmpz_comb_clear(comb);return status;
}
int main(int argc,char**argv){
 assert(argc>=2);string cmd=argv[1];
 if(cmd=="pack"){assert(argc==4);pack(argv[2],argv[3]);return 0;}
 if(cmd=="control"){
    synthetic=true;vector<ulong> p={1009,1013,1019,1021,1031};vector<U> v;
    for(ulong q:p)for(int j=0;j<10;j++)v.push_back((q+j-4)*n_invmod(j%2?7:11,q)%q);
    assert(!lift(p,v,10,2,nullptr));v.back()++;assert(lift(p,v,10,2,nullptr)==2);
    puts("common denominator 77 recovered, corrupted residue rejected");return 0;
 }
 assert(cmd=="row"&&argc==6);int i=atoi(argv[3]),hold=atoi(argv[4]);assert(i>=0&&i<M);
 size_t start=(M+2);for(int j=0;j<i;j++)start+=width(j);
 std::ifstream input(argv[2]);assert(input);
 string path;vector<U> sig,header(M+2),res;vector<ulong> primes;std::set<ulong> seen;
 while(std::getline(input,path)){
    if(path.empty())continue;
    FILE*fp=fopen(path.c_str(),"rb");assert(fp);
    assert(fread(header.data(),sizeof(U),header.size(),fp)==header.size());
    U p=header[1];assert(header[0]==magic&&p>1000&&n_is_prime(p)&&seen.insert(p).second);
    header[1]=0;if(sig.empty())sig=header;assert(sig==header);
    assert(fseek(fp,start*sizeof(U),SEEK_SET)==0);
    size_t off=res.size();res.resize(off+width(i));
    assert(fread(res.data()+off,sizeof(U),width(i),fp)==width(i));
    for(int j=0;j<width(i);j++)assert(res[off+j]<p);
    fclose(fp);primes.push_back(p);
 }
 assert(primes.size()>=size_t(hold+2));
 string tmp=string(argv[5])+".part";FILE*op=fopen(tmp.c_str(),"w");assert(op);
 fprintf(op,"%u %d\n",sig[2+i],width(i)/W-1);
 int code=lift(primes,res,width(i),hold,op);assert(!fclose(op));
 if(code)remove(tmp.c_str());else assert(!rename(tmp.c_str(),argv[5]));
 return code;
}
