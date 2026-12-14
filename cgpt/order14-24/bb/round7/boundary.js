// Independent residue certificates and exact cubic Taylor series. Node.js 18+.
"use strict";

let p=1000003;
function pow(x,n){let v=1;for(;n;n>>=1,x=x*x%p)if(n&1)v=v*x%p;return (v+p)%p}
function inv(x){if(!(x%p))throw Error("inverting 0");return pow(x,p-2)}
function trim(v){while(v.length&&!v.at(-1))v.pop();return v}
function plus(a,b,c=1,shift=0){let r=a.slice();while(r.length<b.length+shift)r.push(0);for(let i=0;i<b.length;i++)r[i+shift]=(r[i+shift]+c*b[i])%p;return trim(r)}
function scale(a,s){return trim(a.map(x=>x*s%p))}
function mul(a,b){let z=Array(a.length+b.length).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return trim(z.map(v=>v%p))}
function div(f,g){let u=inv(g.at(-1)),r=f.slice(),q=[];while(r.length>=g.length){let j=r.length-g.length,h=r.at(-1)*u%p;q[j]=h;for(let i=0;i<g.length;i++)r[i+j]=(r[i+j]-h*g[i])%p;trim(r)}return [Array.from(q,x=>x||0),r]}
function quo(f,g){let [a,b]=div(f,g);if(b.length)throw Error("not divisible");return a}
function gcd(f,g){while(g.length)[f,g]=[g,div(f,g)[1]];return f.length?scale(f,inv(f.at(-1))).map(x=>(x+p)%p):[]}
function val(f,x){let a=0;for(let i=f.length;i--;)a=(a*x+f[i])%p;return (a+p)%p}
function deriv(f){return trim(f.slice(1).map((v,i)=>v*(i+1)%p))}

function ring(h){
h=scale(h,inv(h.at(-1)));let d=h.length-1;
let r=x=>typeof x=="number"?(x%p?[x%p]:[]):x;
function check(t,msg='check'){if(!t)throw Error(msg)}
function mod(a){a=r(a).slice();for(let i=a.length-1;i>=d;i--){let x=a.pop();if(x)for(let j=0;j<d;j++)a[i-d+j]=(a[i-d+j]-x*h[j])%p}return trim(a)}
function add(...x){let a=[];for(let v of x)a=plus(a,r(v));return a}
function neg(x){return scale(r(x),-1)}
function sub(x,y){return plus(r(x),r(y),-1)}
function prod(...t){let a=[1];for(let v of t){if(!a.length)return [];a=typeof v=='number'?scale(a,v):mod(mul(a,v))}return a}
function unit(a,tag="unit"){let f=h,g=mod(a),x=[],y=[1];while(g.length){let [q,t]=div(f,g);[f,g]=[g,t];[x,y]=[y,sub(x,prod(q,y))]}
 if(f.length!=1)throw Error(tag+" gcd "+(f.length-1)+' '+f.slice(-5).map(t=>(t+p)%p));
 return scale(x,inv(f[0]))}
function rat(x,y){return prod(x,unit(y))}
function ev(a,x){let y=[];for(let i=a.length;i--;)y=add(prod(y,x),a[i]);return y}
function transpose(a){return a[0].map((_,j)=>a.map(v=>v[j]))}
function mdet(M){
 if(!M.length)return [1]
 if(M.length==1)return r(M[0][0]);
 let z=[];
 for(let j=0;j<M.length;j++){let a=r(M[0][j]);if(a.length)z=add(z,prod((j%2)?-1:1,a,mdet(M.slice(1).map(v=>v.filter((_,k)=>j!=k)))))}
 return z
}
function vector(M){let n=M[0].length;return M[0].map((_,i)=>prod(i%2?-1:1,mdet(M.map(v=>v.filter((_,j)=>j!=i)))))}
function solve(M,v,tag='solve'){
 let vv=unit(mdet(M),"cramer"+tag);return M.map((r,i)=>prod(vv,mdet(M.map((a,j)=>a.map((t,l)=>l==i?v[j]:t)))))
}
function rem(a,b){let z=unit(b.at(-1),"poly"),u=a.slice();while(u.length>=b.length){let v=prod(u.at(-1),z),i=u.length-b.length;u.pop();for(let j=0;j<b.length-1;j++)u[i+j]=sub(u[i+j],prod(v,b[j]));while(u.length&&!u.at(-1).length)u.pop()}return u}
function bgcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];let z=unit(a.at(-1));return a.map(e=>prod(e,z))}
const k=mod([0,1]);
function moment(x,k0=k){
 let k=k0;let F=[],q=prod(k,k,add(prod(6,k,k),prod(-15,k),10)),t=[1];
 let a=[[],[1]],b=[[],[]];for(let j=1;j<=5;j++){F[j]=rat(sub(t,q),sub(k,1));a[j+1]=prod(x,a[j]);b[j+1]=add(prod(x,b[j]),F[j]);t=prod(t,k)}
 let L=n=>add(prod(4,n[6]),prod(add(-9,prod(-6,k)),n[5]),prod(add(5,prod(15,k)),n[4]),prod(-10,k,n[3]));
 let A=L(a),B=L(b);return a.map((v,i)=>sub(prod(v,B),prod(b[i],A)))
}
return {d,h,k,r,mod,add,neg,sub,prod,unit,rat,ev,mdet,vector,solve,rem,bgcd,transpose,moment,check}
}
function jac(v){
 let {h,x,n,D,T,s,beta}=v;
 let {mod,prod,unit,add,sub,neg,solve,transpose,mdet,moment,check,k}=ring(h);
 let dx=Array.from({length:5},(_,j)=>moment(add(x,j),v.k||k))
 function diff(y){return prod(inv(12),add(...[-25,48,-36,16,-3].map((m,j)=>prod(m,y[j]))))}
 let nx=transpose(dx).map(diff);

 let nk=transpose(Array.from({length:5},(_,j)=>moment(x,add(v.k||k,j)))).map(diff);
 function eq(dn,dD=0,dT=0,ds=0,db=0){
   let F=[];for(let j=1;j<=6;j++){
    let A=prod(j*(j-1),D,T),B=prod(j,sub(prod(D,s),prod(j+1,add(D,T)))),C=sub(prod(j+1,sub(j+2,s)),beta);
    let dA=prod(j*(j-1),add(prod(dD,T),prod(D,dT))),dB=prod(j,sub(add(prod(dD,s),prod(ds,D)),prod(j+1,add(dD,dT)))),dC=add(prod(-1-j,ds),neg(db));
    check(!add(prod(A,n[j-2]||0),prod(B,n[j-1]),prod(C,n[j])).length,"row"+j);
    F.push(add(prod(A,dn[j-2]||0),prod(B,dn[j-1]),prod(C,dn[j]),prod(dA,n[j-2]||0),prod(dB,n[j-1]),prod(dC,n[j])));
   }return F
 }
 let z=n.map(()=>0),M=transpose([eq(nk),eq(nx),eq(z,1),eq(z,0,1),eq(z,0,0,1),eq(z,0,0,0,1)]);
 let f=mdet(M);
 return {M,f,nk,nx}
}

function scaled(v,t,P=[0,1,2,3]){
 let {h,x,n,D,T,s,beta}=v;let{mod,prod,unit,add,sub,neg,solve,transpose,mdet,moment,check,k,rat}=ring(h);
 n=n.slice();
 let m=[[]];for(let j=1;j<=6;j++)m[j]=add(prod(j,T,n[j-1]),prod(sub(s,j+2),n[j]));
 let a,b;
 if(t){
   let theta=prod(-675,n[2]),r=prod(sub(4,s),675,n[2]),an=rat(sub(prod(D,r),prod(2,T,theta)),sub(6,s));
   a=[an,theta];b=[add(prod(T,theta),prod(sub(s,3),an)),r]
 }
 function rows(y,first){
   let z=[[],[],[],[]];for(let j=1;j<=6;j++){
     z[0].push(t&&j==1?first[0]:y[j]);
     z[1].push(t&&j==1?first[1]:prod(j,y[j-1]));
     z[2].push(j==1?[]:prod(j*(j-1),y[j-2]));
     z[3].push(prod(j,z[1].at(-1)))
   }return z
 }
 let F=rows(n,a),G=rows(m,b);
 let C=[...F.slice(0,2),...G.slice(0,2)];
 let Q=[0,1,2,3,4,5].filter(j=>!P.includes(j));let Z=Q.map(i=>{let r=solve(C.map(row=>P.map(j=>row[j])),C.map(row=>neg(row[i])));return [0,1,2,3,4,5].map(j=>P.includes(j)?r[P.indexOf(j)]:j==i?[1]:[])})
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>transpose(B).map(col=>dot(row,col)));
 let H=Z.map(row=>[dot(row,F[2]),dot(row,G[2])]),L=Z.map(row=>solve(transpose(H),[dot(row,F[3]),dot(row,G[3])],"H"));
 let V=mm(L,Z);
 let W=Z.map((row,i)=>row.map((v,j)=>add(prod(j+2,v),prod(t&&j==0||j==5?0:-j-2,V[i][j+1]||0),prod(t&&j==1?675:0,V[i][0]))));
 let S=W.map(r=>Q.map(j=>r[j]));
 let A=mm(S,Z);check(W.every((r,i)=>r.every((v,j)=>!sub(v,A[i][j]).length)),"mem");
 let trLS=tr(mm(L,S));
 let tau=mdet(L.map((r,i)=>r.map((z,j)=>sub(i==j?trLS:0,prod(z,tr(S))))));
 return tau
}


function test(v,t,singular=false){
 const {k:k0,h,prod,unit,moment,check,sub,add,mdet}=ring(v.h), {n,x,D,T}=v;
 const k=v.k||k0;
 check(!gcd(h,deriv(h)).slice(1).length,'inseparable')
 check(moment(x,k).every((a,i)=>!sub(a,n[i]).length),'moments')
 if(t)check(!n[1].length,'n1');
 let M=[];
 for(let j=4;j<=6;j++)M.push([prod(j,sub(prod(j-1,D,n[j-2]),prod(j+1,n[j-1]))),sub(prod(j,D,n[j-1]),prod(j+1,n[j])),n[j]]);
 let guards=[k,sub(k,1),x,sub(D,x),sub(T,x),n[t?2:1],n[6],mdet(M),D,T,singular?1:sub(D,T),
   add(prod(6,k,x,x),prod(-15,k,x),prod(10,k),prod(-4,x,x,x),prod(9,x,x),prod(-5,x))];
 guards.forEach((a,i)=>unit(a,'guard'+i))
 unit(jac(v).f,'jacobian');
 if(singular)return h.length-1;
 let a=scaled(v,t,t?[0,1,2,3]:[2,3,4,5]);
 unit(a,"scaled trace");
 return h.length-1
}

function rational(cubic){
 const [u,v,w,z]=cubic.map(BigInt);
 const check=(b,tag='check')=>{if(!b)throw Error(tag)};
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
 function canon(a,b,c,d){
   if(!d)throw Error("zero denominator");
   if(!(a||b||c))return [];
   let g=gcd(d,gcd(c,gcd(a,b)));if((g<0n)!=(d<0n))g=-g;
   return [a/g,b/g,c/g,d/g]
 }
 function r(x){return Array.isArray(x)?x:x?[BigInt(x),0n,0n,1n]:[]}
 function add(...args){
   let t=[];
   for(let b of args){b=r(b);if(!b.length)continue;
      if(!t.length)t=b;else t=canon(t[0]*b[3]+b[0]*t[3],t[1]*b[3]+b[1]*t[3],t[2]*b[3]+b[2]*t[3],t[3]*b[3])}
   return t
 }
 function times(a,b){
   if(!a.length||!b.length)return [];
   let [i,j,l,t]=a,[I,J,L,T]=b;
   let A=i*I,B=i*J+j*I,C=i*L+j*J+l*I,D=j*L+l*J,E=l*L;
   D=D*z-E*w;C=C*z-E*v;B=B*z-E*u;
   return canon(A*z*z-D*u,B*z-D*v,C*z-D*w,t*T*z*z)
 }
 function prod(...args){let t=r(1);for(let b of args)t=times(t,r(b));return t}
 const neg=x=>prod(-1,x),sub=(a,b)=>add(a,neg(b)),k=canon(0n,1n,0n,1n);
 function unit(x){
   x=r(x);if(!x.length)throw Error("zero in field");
   if(!x[1]&&!x[2])return canon(x[3],0n,0n,x[0]);
   let [a,b,c,t]=x,[A,B,C,T]=prod(x,k),[d,e,f,g]=prod(x,k,k);
   let J=canon((B*f-C*e)*t,(c*e-b*f)*T,(b*C-c*B)*g,1n),L=prod(J,x);
   check(L.length&&!L[1]&&!L[2]);return prod(J,unit(L))
 }
 const rat=(a,b)=>prod(a,unit(b)),transpose=A=>A[0].map((_,j)=>A.map(row=>row[j]));
 function invert(A){
   let n=A.length,q=A.map((row,j)=>[...row,...A.map((_,l)=>r(l==j?1:0))]);
   for(let i=0;i<n;i++){
     let j=q.findIndex((row,m)=>m>=i&&row[i].length);check(j>=0,'singular matrix');
     [q[i],q[j]]=[q[j],q[i]];let z=unit(q[i][i]);q[i]=q[i].map(t=>prod(t,z));
     for(let l=0;l<n;l++)if(l!=i){let v=q[l][i];q[l]=q[l].map((t,m)=>sub(t,prod(v,q[i][m])))}
   }
   return q.map(row=>row.slice(n))
 }
 return {k,check,r,add,sub,neg,prod,unit,rat,transpose,invert}
}

function exact(cubic,s0,cap=6){
 let R=rational(cubic),N=cap;
 let v={s:R.r(s0),beta:R.r(6-2*s0),x:R.sub(1,R.k),D:R.unit(2),T:R.unit(2)};
 let c=[[],R.r(1)],lit=x=>typeof x=='number'?[R.r(x)]:x, con=a=>[a],ce=(a,i)=>a[i]||[];
 function add(...args){let v=[];for(let a of args){a=lit(a);for(let j=0;j<a.length;j++)v[j]=R.add(v[j]||[],a[j])}return v}
 function prod(...args){let v=[R.r(1)];for(let a of args){a=lit(a);let b=[];for(let j=0;j<a.length;j++)for(let i=0;i<v.length&&i+j<N;i++)b[i+j]=R.add(b[i+j]||[],R.prod(v[i],a[j]));v=b}return v}
 let neg=a=>prod(-1,a),sub=(a,b)=>add(a,neg(b));
 function unit(a){a=lit(a);let b=[R.unit(a[0])];for(let i=1;i<N;i++){let t=[];for(let j=1;j<=i&&j<a.length;j++)t=R.add(t,R.prod(a[j],b[i-j]));b[i]=R.prod(-1,t,b[0])}return b}
 let rat=(a,b)=>prod(a,unit(b));
 let J=[[ -3024,75600,-554400,1663200,-2162160,1009008],[75600,-1852200,13305600,-39085200,49729680,-22702680],[-554400,13305600,-93693600,269992800,-337296960,151351200],[1663200,-39085200,269992800,-764656200,940539600,-416215800],[-2162160,49729680,-337296960,940539600,-1141620480,499458960],[1009008,-22702680,151351200,-416215800,499458960,-216432216]];
 let cp=[1];for(let i=0;i<7;i++)cp.push(prod(cp.at(-1),c));
 function integr(n){
 let f=J.map(row=>add(...row.map((b,i)=>prod(b,cp[i+1],n[i+1])))),Jf=add(...f.map((a,i)=>prod(a,con(R.unit(i+2))))),f1=prod(f[0],con(R.unit(56))),m=add(...f.map((a,i)=>prod(a,con(R.unit((i+2)*(i+3))))));
 return [m,f1,Jf,prod(c,sub(Jf,f1))]
 }
 let eqs=(k,x,D,T,s,beta)=>{
   let n=moment(x,k),[theta,f1,Jf,af]=integr(n);n[0]=theta;
   let m=[add(prod(T,af),prod(sub(s,2),theta),f1)];for(let j=1;j<=6;j++)m[j]=add(prod(j,T,n[j-1]),prod(sub(s,j+2),n[j]));
   let am=integr(m)[3];
   return {n,m,af,am,eq:m.slice(1).map((v,i)=>sub(sub(prod(i+1,D,m[i]),prod(i+2,v)),prod(beta,n[i+1])))}
 };
 let F=[R.k,v.x,v.D,v.T,v.s,v.beta].map(con),k=F[0];
 function moment(x,k){
 let A0=[],q=prod(k,k,add(prod(6,k,k),prod(-15,k),10)),t=1;
 let a=[[],1],b=[[],[]];let den=unit(sub(k,1));
 for(let j=1;j<=5;j++){A0[j]=prod(sub(t,q),den);a[j+1]=prod(x,a[j]);b[j+1]=add(prod(x,b[j]),A0[j]);t=prod(t,k)}
 let L=n=>add(prod(4,n[6]),prod(add(-9,prod(-6,k)),n[5]),prod(add(5,prod(15,k)),n[4]),prod(-10,k,n[3]));
 let A=L(a),B=L(b);return a.map((v,i)=>sub(prod(v,B),prod(b[i],A)))
 }
 N=2;
 let base=eqs(...F).eq;
 let A=R.transpose(F.map((_,i)=>{
    let q=F.slice();q[i]=add(q[i],c);let {eq}=eqs(...q);
    R.check(eq.every(a=>!a[0].length),"constant equations");return eq.map((a,j)=>R.sub(a[1],base[j][1]));
 }));
 let Ai=R.invert(A);
 for(let j=1;j<cap;j++){
   N=j+1;
   let {eq}=eqs(...F);
   Ai.forEach((row,i)=>F[i].push(R.neg(R.add(...row.map((a,l)=>R.prod(a,ce(eq[l],j)))))))
 }
 let {eq,n,m,af,am}=eqs(...F);
 R.check(eq.every(a=>a.every(b=>!b.length)),'residual');
 let ord=a=>a.findIndex(x=>x.length);
 function rows(y,f){
   let z=[[],[],[],[]];for(let j=1;j<=6;j++){
     z[0].push(y[j]);z[1].push(prod(j,y[j-1]));
     z[2].push(j==1?f:prod(j*(j-1),y[j-2]));z[3].push(prod(j,z[1].at(-1)))
   }return z
 }
 let A1=rows(n,af),A2=rows(m,am),C=[...A1.slice(0,2),...A2.slice(0,2)];
 function det(M){
   if(M.length==1)return M[0][0];
   return add(...M[0].map((z,i)=>prod(z,i%2?-1:1,det(M.slice(1).map(r=>r.filter((_,j)=>i!=j))))))
 }
 function adj(A){return [[A[1][1],neg(A[0][1])],[neg(A[1][0]),A[0][0]]]}
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>R.transpose(B).map(col=>dot(row,col)));
 let M=C.map(row=>row.slice(2)),id=unit(det(M));
 let Z=[0,1].map(i=>[i?0:1,i?1:0,...M.map((_,j)=>neg(prod(id,det(M.map((row,l)=>row.map((z,a)=>a==j?C[l][i]:z))))))]);
 let H=Z.map(row=>[dot(row,A1[2]),dot(row,A2[2])]),d=det(H);
 let L=mm(Z.map(row=>[dot(row,A1[3]),dot(row,A2[3])]),adj(H));
 let V=mm(L,Z);
 let W=Z.map((row,i)=>row.map((z,j)=>add(prod(j+2,z,d),prod(j==5?0:-j-2,V[i][j+1]||0),prod([-54,675,-3300,7425,-7722,3003][j],cp[j+1],V[i][0]))));
 let S=W.map(row=>row.slice(0,2)),P=mm(S,Z);R.check(W.every((row,i)=>row.every((q,j)=>sub(q,P[i][j]).every(e=>!e.length))),'membership');
 let trLS=tr(mm(L,S));
 let tau=det(L.map((r,i)=>r.map((z,j)=>sub(i==j?trLS:0,prod(z,tr(S))))));
 R.unit(k[1]);R.unit(d[ord(d)]);R.unit(tau[ord(tau)]);return {d:ord(d),num:ord(tau),tau:2+ord(tau)-4*ord(d)};
}

function execute(data,write){
 const k2=[1,-6,-9,66,585,-918,360], k3=[-1,7,-7,10],k4=[1,-3,-9,6];
 const check=(v,tag)=>{if(!v)throw Error(tag)};
 const L=[data[0].h,data[1].h,k2,k3,k4];
 for (let i=0;i<L.length;i++){
   check(gcd(L[i],deriv(L[i])).length==1,'inseparable support');
   for(let j=0;j<i;j++)check(gcd(L[i],L[j]).length==1,'overlap')
 }
 const degrees=[110,80,12];
 for(let [i,v] of data.entries()){
   let R=ring(v.h);
   v.n=R.moment(v.x,v.k||R.k)
   if(i==2){
      check(!R.ev(k2,v.k).length,'base');
      check(!R.sub(R.add(v.k,v.D),R.k).length,'primitive element')
   }
   let count=test(v,i==1);
   check(count==degrees[i],'degree');
   write('p=1000003 group '+i+' degree '+count+' units and local rows pass, order 2')
 }
 let bad=JSON.parse(JSON.stringify(data[0]));bad.D[0]+=1;
 let failed=false;try{test(bad,false)}catch(e){failed=true}
 check(failed,'accepted wrong node');write('perturbed node rejected');
 for(let [h,s,m] of [[k3,7,2],[k4,9,3]]){
   // The reductions are etale. Verify the affine guards used to reach C.
   let B=ring(h),x=B.sub(1,B.k);
   test({h:B.h,n:B.moment(x),x,D:B.r(inv(2)),T:B.r(inv(2)),s:B.r(s),beta:B.r(6-2*s)},false,true);
   let w=exact(h,s);
   check(w.d==1 && w.num==m+2 && w.tau==m,'wrong order');
   write('rational cubic ['+h+'], s='+s+', determinant order '+w.d+', numerator order '+w.num+', trace order '+w.tau)
 }
 write('208 zero-scale branches contribute 419.')
}

function scaled3(v,t,P=[0,1,2,3]){
 let {h,x,n,D,T,s,beta}=v;let{mod,prod,unit,add,sub,neg,solve,transpose,mdet,moment,check,k,rat}=ring(h);
 n=n.slice();
 let m=[[]];for(let j=1;j<=6;j++)m[j]=add(prod(j,T,n[j-1]),prod(sub(s,j+2),n[j]));
 let a,b;
 if(t){
   let theta=prod(3300,n[3]),r=prod(sub(s,5),theta),an=rat(sub(prod(2,T,theta),prod(D,r)),prod(2,sub(s,7)));
   let an2=rat(prod(-2,add(prod(D,T,theta),prod(sub(prod(s,D),prod(3,add(D,T))),an))),sub(s,8));
   a=[theta,an,an2];b=[r,add(prod(T,theta),prod(sub(s,3),an)),add(prod(2,T,an),prod(sub(s,4),an2))]
 }
 function rows(y,first){
   let z=[[],[],[],[]];for(let j=1;j<=6;j++){
     z[0].push(t&&j<=2?first[j]:y[j]);
     z[1].push(prod(j,t&&j<=2?first[j-1]:y[j-1]));
     z[2].push(j==1?[]:prod(j*(j-1),t&&j==2?first[0]:y[j-2]));
     z[3].push(prod(j,z[1].at(-1)))
   }return z
 }
 let F=rows(n,a),G=rows(m,b);
 let C=[...F.slice(0,2),...G.slice(0,2)];
 let Q=[0,1,2,3,4,5].filter(j=>!P.includes(j));let Z=Q.map(i=>{let r=solve(C.map(row=>P.map(j=>row[j])),C.map(row=>neg(row[i])));return [0,1,2,3,4,5].map(j=>P.includes(j)?r[P.indexOf(j)]:j==i?[1]:[])})
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>transpose(B).map(col=>dot(row,col)));
 let H=Z.map(row=>[dot(row,F[2]),dot(row,G[2])]),L=Z.map(row=>solve(transpose(H),[dot(row,F[3]),dot(row,G[3])],"H"));
 let V=mm(L,Z);
 let W=Z.map((row,i)=>row.map((v,j)=>add(prod(j+2,v),prod(t&&j==1||j==5?0:-j-2,V[i][j+1]||0),prod(t&&j==2?-3300:0,V[i][0]))));
 let S=W.map(r=>Q.map(j=>r[j]));
 let A=mm(S,Z);check(W.every((r,i)=>r.every((v,j)=>!sub(v,A[i][j]).length)),"mem");
 let trLS=tr(mm(L,S));
 let tau=mdet(L.map((r,i)=>r.map((z,j)=>sub(i==j?trLS:0,prod(z,tr(S))))));
 return tau
}


function three(v,write){
 const R=ring(v.h),{h,check,add,sub,prod,unit,mdet,moment}=R,{k,x,D,T,s,beta}=v;
 v.n=moment(x,k);
 const n=v.n;
 check(h.length==25&&gcd(h,deriv(h)).length==1,'degree or multiplicity');
 check(!sub(add(D,prod(5,x),prod(95,k)),R.k).length,'primitive element');
 check(!n[1].length&&!n[2].length,'low moments');
 check(!R.ev(mul([-1,2],[-1,-3,3]),k).length,'base');
 let M=[];
 for(let j=4;j<=6;j++)M.push([prod(j,sub(prod(j-1,D,n[j-2]),prod(j+1,n[j-1]))),sub(prod(j,D,n[j-1]),prod(j+1,n[j])),n[j]]);
 let guards=[k,sub(k,1),x,sub(D,x),n[3],n[6],mdet(M),D,T,sub(D,T),sub(s,7),sub(s,8),sub(s,5),
   add(prod(6,k,x,x),prod(-15,k,x),prod(10,k),prod(-4,x,x,x),prod(9,x,x),prod(-5,x))];
 guards.forEach((a,i)=>unit(a,'guard'+i))
 let J=jac(v);unit(J.f,'jacobian');
 let theta=prod(3300,n[3]),r=prod(sub(s,5),theta);
 let Y=R.solve(J.M,[sub(prod(2,T,theta),prod(D,r)),prod(-2,D,T,theta),0,0,0,0]);
 let G=gcd(h,sub(T,x));check(gcd(G,sub(Y[3],Y[1])).length==1,'T-X');
 unit(scaled3(v,true,[0,1,2,3]),'scaled trace');
 write('p=1000003 group n1=n2=0 degree 24, order 2. T=X at '+(G.length-1)+' centres, separated at cubic order.');
}

function quad(poly){
 const [u,v,w]=poly.map(BigInt);
 const check=(b,tag='check')=>{if(!b)throw Error(tag)};
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
 function canon(a,b,c,d){
   if(!d)throw Error("zero denominator");
   if(!(a||b||c))return [];
   let g=gcd(d,gcd(c,gcd(a,b)));if((g<0n)!=(d<0n))g=-g;
   return [a/g,b/g,c/g,d/g]
 }
 function r(x){return Array.isArray(x)?x:x?[BigInt(x),0n,0n,1n]:[]}
 function add(...args){
   let t=[];
   for(let b of args){b=r(b);if(!b.length)continue;
      if(!t.length)t=b;else t=canon(t[0]*b[3]+b[0]*t[3],t[1]*b[3]+b[1]*t[3],t[2]*b[3]+b[2]*t[3],t[3]*b[3])}
   return t
 }
 function times(a,b){
   if(!a.length||!b.length)return [];
   let [i,j,l,t]=a,[I,J,L,T]=b;
   let A=i*I,B=i*J+j*I,C=j*J;
   return canon(A*w-C*u,B*w-C*v,0n,t*T*w)
 }
 function prod(...args){let t=r(1);for(let b of args)t=times(t,r(b));return t}
 const neg=x=>prod(-1,x),sub=(a,b)=>add(a,neg(b)),k=canon(0n,1n,0n,1n);
 function unit(x){
   x=r(x);if(!x.length)throw Error("zero in field");
   if(!x[1]&&!x[2])return canon(x[3],0n,0n,x[0]);
   let [a,b,c,t]=x,[A,B,C,T]=prod(x,k);
   let J=canon(B*t,-b*T,0n,1n),L=prod(J,x);
   check(L.length&&!L[1]&&!L[2]);return prod(J,unit(L))
 }
 const rat=(a,b)=>prod(a,unit(b)),transpose=A=>A[0].map((_,j)=>A.map(row=>row[j]));
 function invert(A){
   let n=A.length,q=A.map((row,j)=>[...row,...A.map((_,l)=>r(l==j?1:0))]);
   for(let i=0;i<n;i++){
     let j=q.findIndex((row,m)=>m>=i&&row[i].length);check(j>=0,'singular matrix');
     [q[i],q[j]]=[q[j],q[i]];let z=unit(q[i][i]);q[i]=q[i].map(t=>prod(t,z));
     for(let l=0;l<n;l++)if(l!=i){let v=q[l][i];q[l]=q[l].map((t,m)=>sub(t,prod(v,q[i][m])))}
   }
   return q.map(row=>row.slice(n))
 }
 return {k,check,r,add,sub,neg,prod,unit,rat,transpose,invert}
}

function ext(i,j){
 let A=quad([-17,-17,18]),K=i==4?A.k:j==6?A.rat(5,3):A.r(2),X=i==4?A.rat(A.add(-1,A.prod(9,K)),6):j==6?A.rat(5,2):A.r(4);
 let {add:ap,sub:as,prod:am,rat:ar}=A;
 let a=[[],A.r(1)],b=[[],[]],q=am(K,K,ap(am(6,K,K),am(-15,K),10)),t=A.r(1);
 for(let l=1;l<=5;l++){a.push(am(X,a[l]));b.push(ap(am(X,b[l]),ar(as(t,q),as(K,1))));t=am(t,K)}
 let L=n=>ap(am(4,n[6]),am(ap(-9,am(-6,K)),n[5]),am(ap(5,am(15,K)),n[4]),am(-10,K,n[3]));
 let n=l=>as(am(a[l],L(b)),am(b[l],L(a))),Z=ar(am(-(i-2)*(j-2),n(2)),am(i+1,j==6?-3003:-7425,n(j)));
 A.unit(Z);
 let make=(a,b=[])=>a.length||b.length?[a,b]:[],r=x=>Array.isArray(x)?x:make(A.r(x));
 function add(...args){let a=[],b=[];for(let x of args){x=r(x);if(x.length){a=ap(a,x[0]);b=ap(b,x[1])}}return make(a,b)}
 function prod(...args){let u=r(1);for(let x of args){x=r(x);if(!u.length||!x.length)return [];u=make(ap(am(u[0],x[0]),am(Z,u[1],x[1])),ap(am(u[0],x[1]),am(u[1],x[0])))}return u}
 let neg=x=>prod(-1,x),sub=(a,b)=>add(a,neg(b));
 function unit(x){let [a,b]=r(x),z=A.unit(as(am(a,a),am(Z,b,b)));return make(am(z,a),am(-1,b,z))}
 let rat=(x,y)=>prod(x,unit(y));
 function invert(M){
   let n=M.length,q=M.map((row,j)=>[...row,...M.map((_,l)=>r(l==j?1:0))]);
   for(let i=0;i<n;i++){
     let j=q.findIndex((row,m)=>m>=i&&row[i].length);A.check(j>=0,'singular matrix');
     [q[i],q[j]]=[q[j],q[i]];let z=unit(q[i][i]);q[i]=q[i].map(t=>prod(t,z));
     for(let l=0;l<n;l++)if(l!=i){let v=q[l][i];q[l]=q[l].map((t,m)=>sub(t,prod(v,q[i][m])))}
   }
   return q.map(row=>row.slice(n))
 }
 return {r,k:make(K),x0:make(X),root:make([],A.r(1)),add,sub,neg,prod,rat,unit,check:A.check,transpose:A.transpose,invert}
}

function infinity(a0,b0,cap){
 let R=b0==6?ext(a0,b0):a0==3?quad([-6,-7,6]):rational([-13,-11,-23,22]),N=cap;
 let c=[[],R.r(1)],lit=x=>typeof x=='number'?[R.r(x)]:x, con=a=>[a],ce=(a,i)=>a[i]||[];
 function add(...args){let v=[];for(let a of args){a=lit(a);for(let j=0;j<a.length;j++)v[j]=R.add(v[j]||[],a[j])}return v}
 function prod(...args){let v=[R.r(1)];for(let a of args){a=lit(a);let b=[];for(let j=0;j<a.length;j++)for(let i=0;i<v.length&&i+j<N;i++)b[i+j]=R.add(b[i+j]||[],R.prod(v[i],a[j]));v=b}return v}
 let neg=a=>prod(-1,a),sub=(a,b)=>add(a,neg(b));
 function unit(a){a=lit(a);let b=[R.unit(a[0])];for(let i=1;i<N;i++){let t=[];for(let j=1;j<=i&&j<a.length;j++)t=R.add(t,R.prod(a[j],b[i-j]));b[i]=R.prod(-1,t,b[0])}return b}
 let rat=(a,b)=>prod(a,unit(b));
 
 let x0=R.x0,v0=R.root,u=c,v=prod(c,c),scale=R.r(1),rho=R.r(1);
 if(b0==5){
  x0=a0==3?R.rat(R.prod(5,R.k),3):R.rat(R.add(-1,R.prod(11,R.k)),7);
  let n0=moment(con(x0),con(R.k));
  rho=R.rat(R.prod(-3*(a0-2),n0[2][0]),R.prod(a0+1,7722,n0[5][0]));
  scale=R.prod(rho,rho,rho);v0=R.prod(rho,rho);u=prod(c,c,con(rho));v=prod(c,c,c);
 }
 R.unit(v0);R.unit(x0);
 let delta=R.add(R.prod(6,R.k,x0,x0),R.prod(-15,R.k,x0),R.prod(10,R.k),R.prod(-4,x0,x0,x0),R.prod(9,x0,x0),R.prod(-5,x0));
 R.unit(delta);
 let cp=[1];for(let i=0;i<8;i++)cp.push(prod(cp.at(-1),u));
 function integral(m){
   let ev=a=>add(...a.map((b,i)=>prod(b,m[i+1])));
   return [ev([54,-675,3300,-7425,7722,-3003]),ev([-54,1350,-9900,29700,-38610,18018]),ev([1566,-26550,148500,-362340,398970,-162162])]
 }
 function eqs(k,x,d,t,s,beta,...h){
   let b=t,w=d;d=prod(v,w);t=prod(v,b);let a=moment(x,k),n=[[]];for(let j=1;j<=b0;j++)n[j]=prod(cp[b0-j],a[j]);for(let j=b0+1;j<=6;j++)n[j]=h[j-b0-1];
   let [theta,f1,af]=integral(n);n[0]=theta;
   let m=[add(prod(t,af),prod(sub(s,2),theta),f1)];for(let j=1;j<=6;j++)m[j]=add(prod(j,t,n[j-1]),prod(sub(s,j+2),n[j]));
   let am=integral(m)[2];
   let eq=m.slice(1).map((v,i)=>sub(sub(prod(i+1,d,m[i]),prod(i+2,v)),prod(beta,n[i+1])));
   eq[0]=add(prod(w,m[0]),prod(-2,b,theta),prod(u,v,con(scale),sub(sub(6,prod(2,s)),beta),a[1]));
   eq[1]=add(prod(2,w,b,theta),prod(2,v,u,con(scale),sub(prod(w,s),prod(3,add(w,b))),a[1]),prod(con(scale),sub(sub(12,prod(3,s)),beta),a[2]));
   let D=prod(u,d),T=prod(u,t);
   for(let j=3;j<=b0;j++)eq[j-1]=add(prod(j*(j-1),D,T,a[j-2]),prod(j,sub(prod(s,D),prod(j+1,add(D,T))),a[j-1]),prod(sub(prod(j+1,sub(j+2,s)),beta),a[j]));
   for(let j=b0+1;j<=6;j++)eq.push(sub(a[j],prod(cp[j-b0],n[j])));
   return {n,m,af,am,eq,a,D,T}
 }
 let F=[R.k,x0,v0,R.rat(R.prod(a0+1,v0),2),R.r(a0+b0+3),R.r(-(a0+1)*(b0+1)),...Array(6-b0).fill([])].map(con),k=F[0];
 function moment(x,k){
 let A0=[],q=prod(k,k,add(prod(6,k,k),prod(-15,k),10)),t=1;
 let a=[[],1],b=[[],[]];let den=unit(sub(k,1));
 for(let j=1;j<=5;j++){A0[j]=prod(sub(t,q),den);a[j+1]=prod(x,a[j]);b[j+1]=add(prod(x,b[j]),A0[j]);t=prod(t,k)}
 let L=n=>add(prod(4,n[6]),prod(add(-9,prod(-6,k)),n[5]),prod(add(5,prod(15,k)),n[4]),prod(-10,k,n[3]));
 let A=L(a),B=L(b);return a.map((v,i)=>sub(prod(v,B),prod(b[i],A)))
 }
 N=2;
 let base=eqs(...F).eq;
 let A=R.transpose(F.map((_,i)=>{
    let q=F.slice();q[i]=add(q[i],c);let {eq}=eqs(...q);
    R.check(eq.every(a=>!a[0].length),"constant equations");return eq.map((a,j)=>R.sub(a[1],base[j][1]));
 }));
 let Ai=R.invert(A);
 for(let j=1;j<cap;j++){
   N=j+1;
   let {eq}=eqs(...F);
   Ai.forEach((row,i)=>F[i].push(R.neg(R.add(...row.map((a,l)=>R.prod(a,ce(eq[l],j)))))))
 }
 let {eq,n,m,af,am,a,D,T}=eqs(...F);
 R.check(eq.every(a=>a.every(b=>!b.length)),'residual');
 let ord=a=>a.findIndex(x=>x.length);
 function rows(y,f){
   let z=[[],[],[],[]];for(let j=1;j<=6;j++){
     z[0].push(y[j]);z[1].push(prod(j,y[j-1]));
     z[2].push(j==1?f:prod(j*(j-1),y[j-2]));z[3].push(prod(j,z[1].at(-1)))
   }return z
 }
 let A1=rows(n,af),A2=rows(m,am),C=[...A1.slice(0,2),...A2.slice(0,2)];
 function det(M){
   if(M.length==1)return M[0][0];
   return add(...M[0].map((z,i)=>prod(z,i%2?-1:1,det(M.slice(1).map(r=>r.filter((_,j)=>i!=j))))))
 }
 function adj(A){return [[A[1][1],neg(A[0][1])],[neg(A[1][0]),A[0][0]]]}
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>R.transpose(B).map(col=>dot(row,col)));
 let piv=[];
 for(let j=4;j<=6;j++)piv.push([prod(j,sub(prod(j-1,D,a[j-2]),prod(j+1,a[j-1]))),sub(prod(j,D,a[j-1]),prod(j+1,a[j])),a[j]]);
 let valunit=f=>{let i=ord(f);R.check(i>=0,'zero series');R.unit(f[i]);return i};
 let checks=[det(piv),D,T,sub(D,T),a[6],k.slice(1),integral(n)[1],integral(m)[1]].map(valunit);
 let zz=[0,1,2,3,4,5],I,id,O=N;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
   let o=ord(det(C.map(r=>r.filter((v,l)=>l!=i&&l!=j))));if(o>=0&&o<O){I=[i,j];O=o}
 }
 R.check(O<N,'C deficient')
 let J=zz.filter(i=>!I.includes(i)),M=C.map(row=>J.map(i=>row[i]));id=unit(det(M).slice(O));
 let Z=I.map(i=>zz.map(j=>I.includes(j)?lit(j==i?1:0):neg(prod(id,det(M.map((row,l)=>row.map((z,a)=>a==J.indexOf(j)?C[l][i]:z))).slice(O)))));
 N-=O;
 let H=Z.map(row=>[dot(row,A1[2]),dot(row,A2[2])]),d=det(H);
 let L=mm(Z.map(row=>[dot(row,A1[3]),dot(row,A2[3])]),adj(H));
 let V=mm(L,Z);
 let W=Z.map((row,i)=>row.map((z,j)=>add(prod(j+2,z,d),prod(j==5?0:-j-2,V[i][j+1]||0),prod([-54,675,-3300,7425,-7722,3003][j],V[i][0]))));
 let S=W.map(row=>I.map(i=>row[i])),P=mm(S,Z);R.check(W.every((row,i)=>row.every((q,j)=>sub(q,P[i][j]).every(e=>!e.length))),'membership');
 let trLS=tr(mm(L,S));
 let tau=det(L.map((r,i)=>r.map((z,j)=>sub(i==j?trLS:0,prod(z,tr(S))))));
 let e=valunit(d),f=valunit(tau);
 return {O,I,N,checks,k:checks[5]+1,d:e,num:f,tau:f-4*e};
}

function checkOrigin(i,write){
 const R=ring(i==4?[9324,10152,-25020,3240,3600]:[13824,15552,-36720,5184,4752]);
 const {h,k:d,r,add,sub,neg,prod,unit,rat,mdet,solve,transpose,check,ev}=R;
 check(gcd(h,deriv(h)).length==1&&h.length==5);
 const k=i==4?rat(5,3):rat(3,2),m=9-i,s=i+9;
 let poly=[[],[[0,0,5,-11,6],[0,5,-1,-9,6],[-5,-11,-9,81,-54],[9,11,-39,-24,36],[-4,-4,36,-24]],[[0,0,5,-11,6],[0,-5,-11,81,-54],[0,9,-39,-24,36],[0,-4,36,-24]],[[0,0,-5,79,-54],[0,0,-41,-24,36],[0,0,36,-24]],[[0,0,0,90,-60],[0,0,-50,-26,36],[0,0,40,-24]],[[0,0,0,100,-60],[0,0,-50,-30,30],[0,0,40,-20]],[[0,0,0,100,-50],[0,0,-50,-25,15],[0,0,40,-15]]];
 let a=poly.map((z,j)=>j?ev(z[0],k):[]);
 let al=rat(a[3],a[1]);
 let t=rat(add(prod(3*(i+5),d),prod((i-3)*3,al)),sub(12,prod(6,d)));
 let H=rat(prod(-5*(i-1),a[1]),sub(prod(i+1,d),prod(2,t)));
 let cube=rat(H,prod(-3003,a[6]));
 unit(cube);unit(d);unit(t);unit(sub(d,t));unit(sub(d,1));unit(sub(t,1));
 unit(ev(deriv(poly[m][0]),k));
 unit(i==4?a[4]:sub(prod(3,d,a[2]),prod(5,a[3])));
 // Row m gives the following value for (k-k0)/X times a nonzero constant.
 let off=add(prod((m-i)*(m-6),ev(poly[m][1],k)),prod(m,sub(prod(s-m-1,d),prod(m+1,t)),a[m-1]),m==4?prod(12,d,t,a[2]):0);
 unit(off);
 check(!a[m].length);unit(a[i]);unit(a[6]);
 check(!add(prod(2,d,t,H),prod(2,sub(prod(i+6,d),prod(3,t)),a[1]),prod(4*(i-2),a[2])).length);
 check(!add(prod(6,d,t,a[1]),prod(3,sub(prod(i+5,d),prod(4,t)),a[2]),prod(3*(i-3),a[3])).length);
 let A=[H,a[1],a[2],a[3],a[4]],B=[prod(i+1,H)];
 for(let j=1;j<=4;j++)B[j]=add(prod(s-2-j,A[j]),j<4?prod(j,t,A[j-1]):0);
 const J=[1,2,3,m];
 let E=[A,B].map(v=>J.map(j=>prod(j,v[j-1])));
 let H0=[A,B].map(v=>J.map(j=>j==1||j==5?[]:prod(j*(j-1),v[j-2])));
 let T0=E.map(row=>row.map((v,j)=>prod(v,J[j])));
 let Z=[2,3].map(j=>[...solve(E.map(row=>row.slice(0,2)),E.map(row=>neg(row[j]))),r(j==2?1:0),r(j==3?1:0)]);
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>transpose(B).map(col=>dot(row,col)));
 let HH=mm(Z,transpose(H0)),L=mm(Z,transpose(T0)).map(row=>solve(transpose(HH),row));
 let V=mm(L,Z);
 let W=Z.map((row,j)=>row.map((z,l)=>add(prod(J[l]+1,z),l<2||l==2&&m==4?prod(-J[l]-1,V[j][l+1]):0)));
 let S=W.map(row=>row.slice(2)),P=mm(S,Z);check(W.every((row,j)=>row.every((q,l)=>!sub(q,P[j][l]).length)),'membership');
 let trLS=tr(mm(L,S));
 let tau=mdet(L.map((row,j)=>row.map((z,l)=>sub(j==l?trLS:0,prod(z,tr(S))))));
 unit(tau);
 write('X=0, k='+(i==4?'5/3':'3/2')+', 4 choices of d, 3 of w, trace order 2');
}


function specialExt(){let W=quad([-4,0,81081]);return {...W,k:W.rat(3,2),x0:W.r(2),y:W.rat(13,8),root:W.k}}
function rank5(a0,b0,cap){
 let R=b0==6?specialExt(a0,b0):a0==3?quad([-6,-7,6]):rational([-13,-11,-23,22]),N=cap;
 let c=[[],R.r(1)],lit=x=>typeof x=='number'?[R.r(x)]:x, con=a=>[a],ce=(a,i)=>a[i]||[];
 function add(...args){let v=[];for(let a of args){a=lit(a);for(let j=0;j<a.length;j++)v[j]=R.add(v[j]||[],a[j])}return v}
 function prod(...args){let v=[R.r(1)];for(let a of args){a=lit(a);let b=[];for(let j=0;j<a.length;j++)for(let i=0;i<v.length&&i+j<N;i++)b[i+j]=R.add(b[i+j]||[],R.prod(v[i],a[j]));v=b}return v}
 let neg=a=>prod(-1,a),sub=(a,b)=>add(a,neg(b));
 function unit(a){a=lit(a);let b=[R.unit(a[0])];for(let i=1;i<N;i++){let t=[];for(let j=1;j<=i&&j<a.length;j++)t=R.add(t,R.prod(a[j],b[i-j]));b[i]=R.prod(-1,t,b[0])}return b}
 let rat=(a,b)=>prod(a,unit(b));
 
 let x0=R.x0,v0=R.root,u=c,v=prod(c,c),scale=R.r(1),rho=R.r(1);
 if(b0==5){
  x0=a0==3?R.rat(R.prod(5,R.k),3):R.rat(R.add(-1,R.prod(11,R.k)),7);
  let n0=moment(con(x0),con(R.k));
  rho=R.rat(R.prod(-3*(a0-2),n0[2][0]),R.prod(a0+1,7722,n0[5][0]));
  scale=R.prod(rho,rho,rho);v0=R.prod(rho,rho);u=prod(c,c,con(rho));v=prod(c,c,c);
 }
 R.unit(v0);R.unit(x0);
 let delta=R.add(R.prod(6,R.k,x0,x0),R.prod(-15,R.k,x0),R.prod(10,R.k),R.prod(-4,x0,x0,x0),R.prod(9,x0,x0),R.prod(-5,x0));
 
 let cp=[1];for(let i=0;i<8;i++)cp.push(prod(cp.at(-1),u));
 function integral(m){
   let ev=a=>add(...a.map((b,i)=>prod(b,m[i+1])));
   return [ev([54,-675,3300,-7425,7722,-3003]),ev([-54,1350,-9900,29700,-38610,18018]),ev([1566,-26550,148500,-362340,398970,-162162])]
 }
 function eqs(k,x,d,t,s,beta,y,...h){
   let b=t,w=d;d=prod(v,w);t=prod(v,b);let a=moment(x,k,y),n=[[]];for(let j=1;j<=b0;j++)n[j]=prod(cp[b0-j],a[j]);for(let j=b0+1;j<=6;j++)n[j]=h[j-b0-1];
   let [theta,f1,af]=integral(n);n[0]=theta;
   let m=[add(prod(t,af),prod(sub(s,2),theta),f1)];for(let j=1;j<=6;j++)m[j]=add(prod(j,t,n[j-1]),prod(sub(s,j+2),n[j]));
   let am=integral(m)[2];
   let eq=m.slice(1).map((v,i)=>sub(sub(prod(i+1,d,m[i]),prod(i+2,v)),prod(beta,n[i+1])));
   eq[0]=add(prod(w,m[0]),prod(-2,b,theta),prod(u,v,con(scale),sub(sub(6,prod(2,s)),beta),a[1]));
   eq[1]=add(prod(2,w,b,theta),prod(2,v,u,con(scale),sub(prod(w,s),prod(3,add(w,b))),a[1]),prod(con(scale),sub(sub(12,prod(3,s)),beta),a[2]));
   let D=prod(u,d),T=prod(u,t);
   for(let j=3;j<=b0;j++)eq[j-1]=add(prod(j*(j-1),D,T,a[j-2]),prod(j,sub(prod(s,D),prod(j+1,add(D,T))),a[j-1]),prod(sub(prod(j+1,sub(j+2,s)),beta),a[j]));
   for(let j=b0+1;j<=6;j++)eq.push(sub(a[j],prod(cp[j-b0],n[j])));
   eq.push(ell(a,k));return {n,m,af,am,eq,a,D,T}
 }
 let F=[R.k,x0,v0,R.rat(R.prod(a0+1,v0),2),R.r(a0+b0+3),R.r(-(a0+1)*(b0+1)),R.y,...Array(6-b0).fill([])].map(con),k=F[0];
 function ell(n,k){return add(prod(4,n[6]),prod(add(-9,prod(-6,k)),n[5]),prod(add(5,prod(15,k)),n[4]),prod(-10,k,n[3]))}
 function moment(x,k,y){
   let q=prod(k,k,add(prod(6,k,k),prod(-15,k),10)),t=1;
   let n=[[],y];for(let j=1;j<=5;j++){n.push(add(prod(x,n[j]),rat(sub(t,q),sub(k,1))));t=prod(t,k)}
   return n
 }
 N=2;
 let base=eqs(...F).eq;
 let A=R.transpose(F.map((_,i)=>{
    let q=F.slice();q[i]=add(q[i],c);let {eq}=eqs(...q);
    R.check(eq.every(a=>!a[0].length),"constant equations");return eq.map((a,j)=>R.sub(a[1],base[j][1]));
 }));
 let Ai=R.invert(A);
 for(let j=1;j<cap;j++){
   N=j+1;
   let {eq}=eqs(...F);
   Ai.forEach((row,i)=>F[i].push(R.neg(R.add(...row.map((a,l)=>R.prod(a,ce(eq[l],j)))))))
 }
 let {eq,n,m,af,am,a,D,T}=eqs(...F);
 R.check(eq.every(a=>a.every(b=>!b.length)),'residual');
 let ord=a=>a.findIndex(x=>x.length);
 function rows(y,f){
   let z=[[],[],[],[]];for(let j=1;j<=6;j++){
     z[0].push(y[j]);z[1].push(prod(j,y[j-1]));
     z[2].push(j==1?f:prod(j*(j-1),y[j-2]));z[3].push(prod(j,z[1].at(-1)))
   }return z
 }
 let A1=rows(n,af),A2=rows(m,am),C=[...A1.slice(0,2),...A2.slice(0,2)];
 function det(M){
   if(M.length==1)return M[0][0];
   return add(...M[0].map((z,i)=>prod(z,i%2?-1:1,det(M.slice(1).map(r=>r.filter((_,j)=>i!=j))))))
 }
 function adj(A){return [[A[1][1],neg(A[0][1])],[neg(A[1][0]),A[0][0]]]}
 let dot=(a,b)=>add(...a.map((v,j)=>prod(v,b[j]))),tr=A=>add(A[0][0],A[1][1]),mm=(A,B)=>A.map(row=>R.transpose(B).map(col=>dot(row,col)));
 let piv=[];
 for(let j=4;j<=6;j++)piv.push([prod(j,sub(prod(j-1,D,a[j-2]),prod(j+1,a[j-1]))),sub(prod(j,D,a[j-1]),prod(j+1,a[j])),a[j]]);
 let valunit=f=>{let i=ord(f);R.check(i>=0,'zero series');R.unit(f[i]);return i};
 let x=F[1];let guard=add(prod(6,k,x,x),prod(-15,k,x),prod(10,k),prod(-4,x,x,x),prod(9,x,x),prod(-5,x));let checks=[guard,det(piv),D,T,sub(D,T),a[6],k.slice(1),integral(n)[1],integral(m)[1]].map(valunit);
 let zz=[0,1,2,3,4,5],I=[2,3],id,O=3;R.check(valunit(det(C.map(row=>[row[0],row[1],row[4],row[5]])))==O);
 let J=zz.filter(i=>!I.includes(i)),M=C.map(row=>J.map(i=>row[i]));id=unit(det(M).slice(O));
 function shifted(t){R.check(t.slice(0,O).every(f=>!f.length));return t.slice(O)}
 let Z=I.map(i=>zz.map(j=>I.includes(j)?lit(j==i?1:0):neg(prod(id,shifted(det(M.map((row,l)=>row.map((z,a)=>a==J.indexOf(j)?C[l][i]:z))))))));
 N-=O;
 let H=Z.map(row=>[dot(row,A1[2]),dot(row,A2[2])]),d=det(H);
 let L=mm(Z.map(row=>[dot(row,A1[3]),dot(row,A2[3])]),adj(H));
 let V=mm(L,Z);
 let W=Z.map((row,i)=>row.map((z,j)=>add(prod(j+2,z,d),prod(j==5?0:-j-2,V[i][j+1]||0),prod([-54,675,-3300,7425,-7722,3003][j],V[i][0]))));
 let S=W.map(row=>I.map(i=>row[i])),P=mm(S,Z);R.check(W.every((row,i)=>row.every((q,j)=>sub(q,P[i][j]).every(e=>!e.length))),'membership');
 let trLS=tr(mm(L,S));
 let tau=det(L.map((r,i)=>r.map((z,j)=>sub(i==j?trLS:0,prod(z,tr(S))))));
 let e=valunit(d),f=valunit(tau);
 return {O,I,N,checks,k:checks[6]+1,d:e,num:f,tau:f-4*e};
}
function runRoundSeven(data,write){
 let {zero,third}=data;
 execute(zero,write);three(third,write);
 for(let [a,b,N,expected] of [[3,5,24,1],[4,5,19,2],[4,6,17,4],[3,6,26,4]]){
    let result=infinity(a,b,N);
    if(result.tau!==expected || result.k!==(b===5?5:3)) throw Error('infinity group');
    write('infinite scale '+a+','+b+' '+JSON.stringify(result));
 }
 checkOrigin(4,write);checkOrigin(5,write);
 let exceptional=rank5(5,6,32);
 if(exceptional.tau!==4||exceptional.k!==3) throw Error('indeterminate opening');
 write('k=3/2, X=2 '+JSON.stringify(exceptional));
 write('467 at scale zero and 88 at infinite scale. Boundary total 555.');
}

if (require.main === module) runRoundSeven(require("./boundary.json"), console.log);
module.exports={runRoundSeven};
