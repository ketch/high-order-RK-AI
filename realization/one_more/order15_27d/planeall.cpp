// For all type-A ends of the lists (unit scale): does v0 satisfy f''(1) = 0 and f(1) = f'(1)?  Counts by the
// orders of the stages 6..12 and by the presence of node 0 / of the node 2 at stage 6.   usage: planeall q endfile...
#include "mid.h"
#include <map>
int main(int ac,char**av){ q=atoi(av[1]); init(); vector<End> L; for(int a=2;a<ac;a++) readends(av[a],L);
  map<string,array<int,2>> cnt;
  for(auto&e:L){ Mat U=nullsp(e.M6,6); if(U.size()!=2) continue; Mat c=nullsp({{U[0][0],U[1][0]}},2); if(c.size()!=1) continue; V o(6),v(5); for(int j=0;j<6;j++) o[j]=((ll)c[0][0]*U[0][j]+(ll)c[0][1]*U[1][j])%q; for(int j=1;j<6;j++) v[j-1]=(ll)(j+1)*o[j]%q;
    bool A=false; for(int w=0;w<q&&!A;w++){ V z(6,0); for(int j=0;j<6;j++) z[j]=md((j?v[j-1]:0)-(ll)w*(j<5?v[j]:0)); Mat M={U[0],U[1],z}; V p; if(rref(M,6,p)==2) A=true; } if(!A) continue;
    ll f2=0,f01=0; for(int j=1;j<=5;j++){ f2+=(ll)j*(j-1)*v[j-1]; f01+=(ll)(1-j)*v[j-1]; } bool pl=(f2%q==0)&&(f01%q==0);
    int o_[8],n_[8]; sscanf(e.path.c_str(),"%d:%d %d:%d %d:%d %d:%d %d:%d %d:%d %d:%d %d:%d",&o_[0],&n_[0],&o_[1],&n_[1],&o_[2],&n_[2],&o_[3],&n_[3],&o_[4],&n_[4],&o_[5],&n_[5],&o_[6],&n_[6],&o_[7],&n_[7]);
    string key; for(int i=1;i<7;i++) key+=to_string(o_[i]); bool z0=false; for(int i=1;i<7;i++) if(n_[i]==0) z0=true; key+= z0?" node0":" -"; key+= n_[1]==2?" c6=2":" c6!=2";
    cnt[key][pl]++; }
  for(auto&kv:cnt) printf("%s: plane %d, not %d\n",kv.first.c_str(),kv.second[1],kv.second[0]); }
