// openings.cpp  MODE P SEED SECONDS      tests of Section 3 of the notes on openings modulo P. Uses the functions of ../order16_end/ends.cpp (included; its main is renamed).
// MODE G: dim F_4 = 3, state gamma (q_8 = 0). Random openings with nine stages; then all stages 10, 11 of order 7 and all stages 12 of order 8.
// MODE H: the same, but only q_9 != 0 is continued after stage 9.
// MODE D: dim F_4 = 4. Random openings with the orders 1,2,(2 or 3),3,4,5 at the stages 2..7; then all stages 8 of orders 5, 6, all stages 9, 10.
// The global fact "no two neighbors among nu_1..nu_4 of r_6 are 0" (lem:two, Step 1; it uses the order conditions, so openings do not know it) is imposed in mode D,
// as c_4 = c_5 != 0 (lem:opening) is in the modes G, H. MODE E = D without this condition (negative control).
// "Order k at stage m": m is not a pivot of F_k. K8: the row that ends at the stage kills K.
#define main main_ends
#include "../order16_end/ends.cpp"
#undef main
#include <cstring>
int KK[9]={0,1,-35,385,-1925,5005,-7007,5005,-1430};
bool killsK(const Pre&p){ M R8=R(p,8,p.n); for(auto&r:R8) if(r.back()){ long s=0; for(size_t i=0;i<r.size();i++){ long v=0,q=1; for(int j=1;j<=8;j++){ q=q*p.c[i+1]%P; v+=md(KK[j])*q%P; } s=(s+r[i]*(v%P))%P; }
   // subtracting earlier rows of R_8 can change the value; here R_8(n-1) = 0 is checked by the caller
   return s==0; } return false; }
bool faithful(const Pre&p,int k,int m){ M r=R(p,k,m); return rankof(act(p,r,k),k)==(int)r.size(); }
string S(const V&v){ string s="{"; for(int x:v) s+=to_string(x)+" "; s.back()='}'; return s; }
int main(int ac,char**av){ char mode=av[1][0]; bool H=mode=='H',EE=mode=='E'; if(H) mode='G'; if(EE) mode='D'; P=atoi(av[2]); rng.seed(atoi(av[3])); double TT=atof(av[4]); INV[1]=1; for(int i=2;i<P;i++) INV[i]=(long)(P-P/i)*INV[P%i]%P;
  auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; map<string,long> cnt;
  while(el()<TT){ Pre p; p.n=1; p.c={0}; p.A={V()}; fill(p); bool ok=true; { int x=1+rng()%(P-1); p=add(p,x,V{x}); }
    int o3[]={0,0,1,2,3,4,4,5,5,6}; int o4[]={0,0,1,2,(rng()%2)?3:2,3,4,5}; int top=mode=='G'?9:7;
    for(int m=3;m<=top&&ok;m++){ V xs(P); for(int i=0;i<P;i++) xs[i]=i; shuffle(xs.begin(),xs.end(),rng); ok=false; if(mode=='G'&&(m==7||m==9)&&rng()%2) swap(xs[0],*find(xs.begin(),xs.end(),p.c[m-2]));
      for(int x:xs){ if(mode=='G'&&m==5&&(x!=p.c[3]||!x)) continue; M L=extend(p,mode=='G'?o3[m]:o4[m],x); if(L.empty()) continue;
        if(mode=='G'&&m==8){ vector<V> g; for(auto&a:L){ Pre q=add(p,x,a); if(spans(q)&&!faithful(q,4,8)) g.push_back(a); } if(g.empty()) continue; L=g; }   // gamma only
        Pre q=add(p,x,L[rng()%L.size()]); if(!spans(q)) continue; if(mode=='G'){ if(m>=6&&q.F[5].size()!=5) continue; if(m==5&&q.F[4].size()!=3) continue; } else { if(m>=5&&q.F[4].size()!=4) continue; if(m>=6&&q.F[5].size()!=5) continue; } p=q; ok=true; break; } }
    if(!ok){ cnt["0 not completed"]++; continue; }
    if(mode=='G'){ if(p.F[4].size()!=3||p.F[5].size()!=5||p.F[6].size()!=7) continue; bool q9=U(p,4,9).size()>0; string st=string(p.c[5]==p.c[6]?"II":"I")+(q9?" gamma, q_9 = 0":" gamma, q_9 != 0"); cnt["1 nine stages: "+st]++; if(H&&q9) continue;
      if(!q9&&!faithful(p,5,9)) cnt["WRONG R_5(9) not faithful: "+st]++; bool one=false;
      for(int x=0;x<P&&el()<TT;x++) for(auto&a:extend(p,7,x)){ Pre q=add(p,x,a); if(!spans(q)) continue; one=true; cnt[string("2 stage 10 of order 7, ")+(x==p.c[8]?"c_10 = c_9: ":"c_10 != c_9: ")+st]++;
          for(int y=0;y<P&&el()<TT;y++){ for(auto&b:extend(q,7,y)){ Pre u=add(q,y,b); if(!spans(u)||u.F[7].size()!=8) continue; cnt["3 stages 10 and 11 of order 7: "+st]++;
                if(q9) for(auto&b8:extend(q,8,y)){ Pre w=add(q,y,b8); if(spans(w)&&killsK(w)) cnt["3k stage 11 of order 8 with K: "+st]++; } }
            if(!q9) for(auto&b:extend(q,6,y)){ if(el()>TT||rng()%8) continue; Pre u=add(q,y,b); if(!spans(u)||u.F[7].size()!=9) continue; cnt["4 stage 10 of order 7, stage 11 a pivot of F_7 (sample): "+st]++; if(!R(u,8,11).empty()) cnt["WRONG R_8(11) != 0"]++;
                for(int z=0;z<P;z++) for(auto&d:extend(u,8,z)){ Pre w=add(u,z,d); if(!spans(w)) continue; cnt["5 then stage 12 of order 8, without K: "+st]++; if(killsK(w)) cnt["5k then stage 12 of order 8 with K (claim: none): "+st]++; } } } }
      if(one) cnt["2a openings with a stage 10 of order 7: "+st]++; }
    else { if(pivots(p.F[5])!=V{2,3,4,5,6}) { cnt["WRONG Piv F_5"]++; continue; } { V w=act(p,R(p,4,6),4)[0]; bool two=false; for(int j=0;j<3;j++) two|=!w[j]&&!w[j+1]; if(two&&!EE){ cnt["0 two neighbors nu_j(r_6) = 0"]++; continue; } } cnt["1 seven stages, dim F_4 = 4, dim F_3 = "+to_string(p.F[3].size())]++;
      for(int x=0;x<P&&el()<TT;x++){ for(auto&a:extend(p,5,x)){ if(el()>TT) break; Pre q=add(p,x,a); if(!spans(q)||q.F[5].size()!=5) continue; bool six=true; for(int y:pivots(q.F[6])) if(y==8) six=false;
          cnt[string("2 stage 8 of order 5: c_7 = c_8 ")+(x==p.c[6]?"yes":"NO")+", also of order 6 "+(six?"yes":"NO")]++; if(!six) continue; if(!faithful(q,4,8)) cnt["WRONG R_4(8) not faithful"]++;
          for(int y=0;y<P;y++){ if(ext(q,6,y)) cnt["WRONG stage 9 of order 6"]++; for(auto&b:extend(q,5,y)){ if(el()>TT) break; if(rng()%4) continue; Pre u=add(q,y,b); if(!spans(u)||u.F[6].size()!=7) continue; cnt["3 nine stages (sample), Piv F_6 = "+S(pivots(u.F[6]))]++; if(!faithful(u,5,9)) cnt["WRONG R_5(9) not faithful"]++;
              for(int z=0;z<P;z++) if(ext(u,7,z)) cnt["WRONG stage 10 of order 7"]++; } } } } } }
  printf("MODE %c P = %d seed %s, %.0f s\n",mode,P,av[3],el()); for(auto&x:cnt) printf("  %8ld  %s\n",x.second,x.first.c_str()); }
