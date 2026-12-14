using Vec=array<E,7>;
using Pair=array<array<E,2>,2>;
static Scalar gram[9][9],inv56;
static const long kp[7]={1,-54,675,-3300,7425,-7722,3003};
static E physical(const Vec& f,const Vec& g,int i,int j){
    // B(f,g), B(J f,g), B(f',g) or B(t f',g).
    E v;
    for(int k=1;k<=6;k++){
        E h;
        for(int l=1;l<=6;l++) if(g[l]){
            Scalar a=gram[k+i][l];
            if(j==1)a=div_int(a,k+1);
            if(j==2)a=mul_int(a,k);
            h=h+scale(g[l],a);
        }
        v=v+f[k]*h;
    }return v;
}
static Vec dop(const Vec& f,const E& z){
    Vec v;E zf=z*f[1];
    for(int j=1;j<=6;j++){
        v[j]=scale(f[j],j)+zf*E(kp[j]);
        if(j<6)v[j]=v[j]-scale(z*f[j+1],j+1);
    }return v;
}
static E det(const Pair& a){return a[0][0]*a[1][1]-a[0][1]*a[1][0];}
static Pair multiply(const Pair&a,const Pair&b){
    Pair r;for(int i=0;i<2;i++)for(int j=0;j<2;j++)r[i][j]=a[i][0]*b[0][j]+a[i][1]*b[1][j];return r;
}
struct Output {E trace;Pair L,S;array<Vec,2>N;int free[2];};
static Output reflected(const Vec& f,const E& z){
    const Vec v=dop(f,z);const Vec *source[2]={&f,&v};
    E m[4][6];
    for(int i=0;i<2;i++)for(int j=1;j<=6;j++)for(int l=1;l<=6;l++){
        m[i][j-1]=m[i][j-1]+scale((*source[i])[l],gram[l][j]);
        m[i+2][j-1]=m[i+2][j-1]+scale((*source[i])[l],div_int(gram[l+1][j],l+1));
    }
    Output out;int piv[4],row=0,free_count=0;
    for(int j=0;j<6;j++){
        int h=row;while(h<4&&!m[h][j])h++;
        if(h==4){if(free_count>=2)throw std::domain_error("rank");out.free[free_count++]=j+1;continue;}
        if(h!=row)for(int l=0;l<6;l++)std::swap(m[h][l],m[row][l]);
        E unit=inverse(m[row][j]);
        for(auto& x:m[row])x=x*unit;
        for(int r=0;r<4;r++)if(r!=row){E mult=m[r][j];for(int l=0;l<6;l++)m[r][l]=m[r][l]-mult*m[row][l];}
        piv[row++]=j;
    }
    if(row!=4)throw std::domain_error("rank");
    Pair H,T;
    for(int i=0;i<2;i++){
        auto& n=out.N[i];n[out.free[i]]=1;
        for(int h=0;h<4;h++)n[piv[h]+1]=E()-m[h][out.free[i]-1];
        for(int j=0;j<2;j++){
            H[i][j]=physical(n,*source[j],-1,2)-scale(n[1]*(*source[j])[1],inv56);
            T[i][j]=physical(n,*source[j],0,2);
        }
    }
    Pair adj={{{H[1][1],E()-H[0][1]},{E()-H[1][0],H[0][0]}}};
    out.L=multiply(T,adj);E id=inverse(det(H));
    for(auto& row:out.L)for(auto& e:row)e=e*id;
    for(int i=0;i<2;i++){
        Vec q,s;
        for(int j=1;j<=6;j++)q[j]=out.L[i][0]*out.N[0][j]+out.L[i][1]*out.N[1][j];
        for(int j=1;j<=6;j++){
            s[j]=scale(out.N[i][j],j+1)+E(kp[j])*q[1];
            if(j<6)s[j]=s[j]-scale(q[j+1],j+1);
        }
        for(int k=0;k<2;k++)out.S[i][k]=s[out.free[k]];
        for(int j=1;j<=6;j++)if(s[j]-out.S[i][0]*out.N[0][j]-out.S[i][1]*out.N[1][j])throw std::domain_error("membership");
    }
    Pair ls=multiply(out.L,out.S);
    E tr=out.S[0][0]+out.S[1][1],b=ls[0][0]+ls[1][1];
    out.trace=(b-tr*out.L[0][0])*(b-tr*out.L[1][1])-tr*tr*out.L[0][1]*out.L[1][0];
    return out;
}
