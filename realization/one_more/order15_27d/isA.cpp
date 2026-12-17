// Is a given v0 (coefficients of t..t^5, any scale, up to a factor) the polynomial of T_5(11) of an end of type A in the
// lists of ../order15_27 (halves_nok, merged mode: a superset of the ends with nodes and functionals in F_q)?
// Type A test and normalization as in ../order15_27/aa.cpp (all v0, also dim Q_2 < 6).  usage: isA q endfile... -- v1 v2 v3 v4 v5 [-- ...]
#include "mid.h"
int main(int ac,char**av){ q=atoi(av[1]); init(); vector<End> L; int a=2; for(;a<ac&&strcmp(av[a],"--");a++) readends(av[a],L);
  auto norm=[&](V v){ int l=0; while(l<(int)v.size()&&!v[l]) l++; if(l==(int)v.size()) return v; int iv=inv_[v[l]]; for(int&x:v) x=(ll)x*iv%q; return v; };
  auto ks=[&](const V&v){ string s; for(int x:v){ s.push_back(x&255); s.push_back(x>>8);} return s; };
  auto scv=[&](V v,int c){ int ic=inv_[c]; ll p=1; for(int&x:v){ p=p*ic%q; x=x*p%q; } return norm(v); };
  unordered_map<string,int> H; unordered_map<string,vector<pair<int,int>>> HP; bool show=getenv("SHOW")!=0; long nA=0;
  for(size_t i=0;i<L.size();i++){ Mat U=nullsp(L[i].M6,6); if(U.size()!=2) continue; Mat c=nullsp({{U[0][0],U[1][0]}},2); if(c.size()!=1) continue; V o(6),v(5); for(int j=0;j<6;j++) o[j]=((ll)c[0][0]*U[0][j]+(ll)c[0][1]*U[1][j])%q; for(int j=1;j<6;j++) v[j-1]=(ll)(j+1)*o[j]%q; bool A=false; for(int w=0;w<q&&!A;w++){ V z(6,0); for(int j=0;j<6;j++) z[j]=md((j?v[j-1]:0)-(ll)w*(j<5?v[j]:0)); Mat M={U[0],U[1],z}; V p; if(rref(M,6,p)==2) A=true; } if(!A) continue; nA++;
    for(int s=1;s<q;s++){ H[ks(scv(v,s))]++; if(show) HP[ks(scv(v,s))].push_back({(int)i,s}); } }
  printf("q %d: %zu ends, %ld of type A, %zu different (v0, scale)\n",q,L.size(),nA,H.size());
  while(a<ac&&!strcmp(av[a],"--")){ a++; V t(5); for(int j=0;j<5;j++) t[j]=md(atoll(av[a+j])); a+=5; auto it=H.find(ks(norm(t))); printf("  target %d %d %d %d %d: %s\n",t[0],t[1],t[2],t[3],t[4], it==H.end()?"NOT a type-A v0 in the lists":("FOUND, ends: "+to_string(it->second)).c_str()); if(show&&it!=H.end()) for(auto&e:HP[it->first]) printf("    %s scale %d\n",L[e.first].path.c_str(),e.second); } }
