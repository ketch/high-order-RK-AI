// Ends of the pattern of the mod-31 self pair: path "4:1 4:a 5:b 5:c 6:c 6:0 7:d 7:e" (orders and unit-scale nodes of the stages 5..12,
// node of stage 8 = node of stage 9, node 0 at stage 10), type A.  Prints a b c d and v0 (unit scale, normalized v5 = 1 if possible).
// usage: fam q endfile...
#include "mid.h"
#include <set>
int main(int ac,char**av){ q=atoi(av[1]); init(); vector<End> L; for(int a=2;a<ac;a++) readends(av[a],L);
  set<string> seen;
  for(auto&e:L){ int o[8],n[8]; if(sscanf(e.path.c_str(),"%d:%d %d:%d %d:%d %d:%d %d:%d %d:%d %d:%d %d:%d",&o[0],&n[0],&o[1],&n[1],&o[2],&n[2],&o[3],&n[3],&o[4],&n[4],&o[5],&n[5],&o[6],&n[6],&o[7],&n[7])!=16) continue;
    int want[8]={4,4,5,5,6,6,7,7}; bool ok=true; for(int i=0;i<8;i++) ok&=o[i]==want[i]; if(!ok||n[3]!=n[4]||n[5]!=0) continue;
    Mat U=nullsp(e.M6,6); if(U.size()!=2) continue; Mat c=nullsp({{U[0][0],U[1][0]}},2); if(c.size()!=1) continue; V oo(6),v(5); for(int j=0;j<6;j++) oo[j]=((ll)c[0][0]*U[0][j]+(ll)c[0][1]*U[1][j])%q; for(int j=1;j<6;j++) v[j-1]=(ll)(j+1)*oo[j]%q;
    bool A=false; for(int w=0;w<q&&!A;w++){ V z(6,0); for(int j=0;j<6;j++) z[j]=md((j?v[j-1]:0)-(ll)w*(j<5?v[j]:0)); Mat M={U[0],U[1],z}; V p; if(rref(M,6,p)==2) A=true; } if(!A) continue;
    if(v[4]){ int iv=inv_[v[4]]; for(int&x:v) x=(ll)x*iv%q; }
    char buf[200]; snprintf(buf,200,"%d %d %d %d | %d %d %d %d %d",n[1],n[2],n[3],n[6],v[0],v[1],v[2],v[3],v[4]); if(seen.insert(buf).second) printf("%s\n",buf); } }
