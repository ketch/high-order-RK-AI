// Payload for the rational fibre reconstructor.
 {
   E v=derivative; // derivative is for unnormalized moving polynomial
   if(!strcmp(mode,"witness")){
      for(int j=23;j<30;j++)inverse(e[j]);
      for(const E*x:std::vector<const E*>{&e[3],&e[22],&D,&c,&u0,&t,&v})inverse(*x);
   }
   E T=t*inverse(u0);
   for(const E& y:vector<E>{v,D*v,c*v,T*v,s*inverse(u0)*v,be*inverse(u0)*v,o.trace*v}){
      for(int j=0;j<324;j++)payload.push_back(nmod_poly_get_coeff_ui(y.p,j));
   }
   for(auto &a:o.N)for(int i=1;i<=6;i++){
      E y=a[i]*v;for(int j=0;j<324;j++)payload.push_back(nmod_poly_get_coeff_ui(y.p,j));
   }
   for(auto &a:o.L)for(auto &b:a){
      E y=b*v;for(int j=0;j<324;j++)payload.push_back(nmod_poly_get_coeff_ui(y.p,j));
   }
   assert(o.free[0]==5&&o.free[1]==6);
   E g=v;
   for(int i=0;i<6;i++){
      E h=g;
      for(int j=0;j<3;j++){
         for(int q=0;q<324;q++)payload.push_back(nmod_poly_get_coeff_ui(h.p,q));
         h=h*D;
      }
      g=g*c;
   }
   return;
 }
