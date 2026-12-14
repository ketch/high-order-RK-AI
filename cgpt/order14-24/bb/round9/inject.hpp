// special-purpose norms, discovery only
 {
 E T=t*inverse(u0),W=c*T, S=s*inverse(u0),U[7],M[7],C[6][6],gp[2];
 E cp(1);for(int j=1;j<=6;j++){U[j]=e[16+j]*cp;cp=cp*c;U[0]=U[0]+scale(U[j],usual[0][j]);M[0]=M[0]+scale(U[j],usual[1][j])+scale(W*U[j],usual[2][j]);}
 for(int j=1;j<=6;j++)M[j]=scale(W*U[j-1]-U[j],j);
 E*cols[]={U,M};
 for(int i=0;i<2;i++)for(int j=1;j<=6;j++){
   E*v=cols[i];C[i][j-1]=v[j];C[2+i][j-1]=scale(v[j-1],j);
   if(j==1){for(int l=1;l<=6;l++)C[4+i][0]=C[4+i][0]+scale(v[l],usual[2][l]);}
   else C[4+i][j-1]=scale(v[j-2],j*(j-1));
 }
 E hh(1);
 for(int i=0;i<6;i++){
   E w=inverse(C[i][i]);hh=hh*C[i][i];
   for(int j=i+1;j<6;j++){
      E v=w*C[j][i];for(int l=i+1;l<6;l++)C[j][l]=C[j][l]-v*C[i][l];
   }
 }
 E X;nmod_poly_set_coeff_ui(X.p,1,1);
 printf("%lu",k);
 for(auto &v:vector<E>{c,D,T,W,S,X,e[17],e[22],e[25],e[3],u0,t,hh,D-T,D-X,T-X,c*X,c*D})printf(" %lu",norm(v));puts("");return;
 }

