// Exact Gaussian moment replay for sextic post-bifurcation coefficients.
"use strict";
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const mul=(x,y)=>R(x[0]*y[0],x[1]*y[1]);
const neg=x=>[-x[0],x[1]];
const div=(x,y)=>R(x[0]*y[1],x[1]*y[0]);
const str=x=>x.map(String).join("/");
const fac=n=>{let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x};
function solve(d){
 const discr=d===3?7:d===4?15:0;
 const E=(a,b=0)=>[Array.isArray(a)?R(...a):R(a),Array.isArray(b)?R(...b):R(b)];
 const A=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])];
 const M=(x,y)=>[add(mul(x[0],y[0]),mul(R(discr),mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))];
 const N=x=>x.map(neg);
 const inv=x=>{let den=add(mul(x[0],x[0]),neg(mul(R(discr),mul(x[1],x[1]))));return[div(x[0],den),div(neg(x[1]),den)]};
 const D=(x,y)=>M(x,inv(y));const zero=x=>x[0][0]===0n&&x[1][0]===0n;
 const pow=(x,n)=>{let y=E(1);for(let i=0;i<n;i++)y=M(y,x);return y};
 const fmt=x=>x.map(str).join(" + sqrt*");
 // Exact sign of a+b sqrt(discr), never infer signs from floating point.
 const sign=x=>{let [a,b]=x,sa=a[0]<0n?-1:a[0]>0n?1:0,sb=b[0]<0n?-1:b[0]>0n?1:0;
   if(!discr||!sb)return sa;if(!sa)return sb;if(sa===sb)return sa;
   let x2=mul(a,a),y2=mul(R(discr),mul(b,b)),dif=add(x2,neg(y2));
   return dif[0]>0n?sa:dif[0]<0n?sb:0};
 const approx=x=>Number(x[0][0])/Number(x[0][1])+Math.sqrt(discr)*Number(x[1][0])/Number(x[1][1]);
 const binom=(a,n)=>{let x=E(1);for(let j=0;j<n;j++)x=D(M(x,A(a,E(-j))),E(j+1));return x};
 // d1 uses x powers; d2 sqrt(X) powers with matching angular charge;
 // d3/4 use X powers directly.
 const laguerre=(k,alpha,m=0)=>Array.from({length:k+1},(_,i)=>[d<=2?m+2*i:i,D(M(E(i%2?-1:1),binom(A(E(k),alpha),k-i)),E(fac(i)))]);
 const nu=E([d-2,2]),p=E([d,2]),rho=d===1?E(10):d===2?E(6):d===3?E(-6,4):E(-4,2);
 const a=D(rho,E(2)),q=D(M(E(4),rho),M(E(d),A(rho,E(-2)))),b=D(q,rho),s=D(q,E(2)),lam=D(E(2),rho);
 const opt2=d===1?E([-111,77]):d===2?E([11,19]):d===3?E([6899749,3972362],[-513065,3972362]):E([9778152,5144749],[-424251,5144749]);
 const P=d===1?[[1,E([3,2])],[3,E(-1)]]:d===2?[[1,E(2)],[3,E(-1)]]:laguerre(2,nu);
 const Q=(d===1?laguerre(3,E([-1,2])):d===2?laguerre(2,E(2),2):laguerre(4,nu)).map(([x,c])=>[x,M(c,opt2)]);
 const S=d===1?laguerre(4,E([1,2]),1):d===2?laguerre(3,E(3),3):laguerre(6,nu);
 const poly=(entries=[])=>new Map(entries);
 function addterm(a,k,c){if(zero(c))return;let z=A(a.get(k)||E(0),c);if(zero(z))a.delete(k);else a.set(k,z)}
 function pmul(a,b,dim,cut=6){let c=new Map;for(let [k,x] of a){let i=k.split(",").map(Number);for(let [l,y]of b){let j=l.split(",").map(Number),u=i.map((a,n)=>a+j[n]);if(u[0]>cut||u[dim-1]>2)continue;addterm(c,u.join(","),M(x,y))}}return c}
 function addp(a,b,scale=E(1)){for(let [k,c]of b)addterm(a,k,M(c,scale));return a}
 const one4=poly([["0,0,0,0",E(1)]]),u=poly();
 for(let [x,c] of P)addterm(u,[1,1,x,0].join(","),c);
 for(let [x,c] of Q)addterm(u,[2,2,x,0].join(","),c);
 for(let [x,c] of S)addterm(u,[3,3,x,1].join(","),c);
 let aa=poly([...one4]),ab=one4;
 for(let j=1;j<=6;j++){ab=pmul(ab,u,4);addp(aa,ab,binom(a,j))}
 let ac=new Map([...aa].map(([k,c])=>{let v=k.split(",").map(Number);v[1]*=-1;return[v.join(","),c]}));
 let sp=pmul(aa,ac,4);
 const mom=(n,lambda)=>{
   if(d===1){if(n%2)return E(0);let v=pow(D(lambda,E(2)),n/2);for(let j=1;j<n;j+=2)v=M(v,E(j));return v}
   if(d===2){if(n%2)return E(0);return M(pow(lambda,n/2),E(fac(n/2)))}
   let v=pow(lambda,n);for(let j=0;j<n;j++)v=M(v,A(p,E(j)));return v;
 };
 let m=new Map,moments=new Map;
 for(let[k,c]of sp){let [t,z,x,v]=k.split(",").map(Number);
   if(d===2&&z!==0)continue; // angular averaging kills nonzero charge
   if(!moments.has(x))moments.set(x,mom(x,lam));
   addterm(m,[t,z,v].join(","),M(c,moments.get(x)));
 }
 m.delete("0,0,0");
 const one3=poly([["0,0,0",E(1)]]);let base=new Map([...one3]),bp=one3;
 for(let j=1;j<=6;j++){bp=pmul(bp,m,3);addp(base,bp,binom(b,j))}
 const massNorm=(p)=>{let x=E(0);for(let [i,a]of p)for(let [j,b]of p)x=A(x,M(M(a,b),mom(i+j,E(1))));return x};
 let mp=massNorm(P),mq=massNorm(Q),ms=massNorm(S);
 let mass=new Map([["2,0,0",mp],["4,0,0",mq],["6,0,2",ms]]);
 let mb=new Map([...one3]),mPow=one3;for(let j=1;j<=3;j++){mPow=pmul(mPow,mass,3);addp(mb,mPow,binom(s,j))}
 addp(base,mb,E(-1));
 const c4=base.get("4,0,0"),C=base.get("6,0,0"),L=base.get("6,0,1"),H=base.get("6,0,2");
 const expected4=d===1?E([-10071,15400]):d===2?E([-86,171]):d===3?E([-5155982813995,8282915011232],[495208712385,4141457505616]):E([-1459878402429,602594160872],[46690168077,75324270109]);
 if(!zero(A(c4,N(expected4))))throw Error("published quartic mismatch d="+d);
 if(sign(H)!==-1)throw Error("bad sextic complement sign d="+d);
 const vopt=D(N(L),M(E(2),H)),c6=A(C,N(D(M(L,L),M(E(4),H))));
 const k=D(N(c4),M(mp,mp)),q2=D(mq,M(mp,mp)),ell=A(D(N(c6),pow(mp,3)),M(N(s),k));
 const ratioCoeffR2=M(E(4),A(A(E(1),M(E(-3),q2)),D(ell,k)));
 const alpha=d===1?E([1,10]):d===2?E([1,6]):D(A(rho,E(d===3?6:4)),M(E(d===3?3:2),pow(rho,2)));
 const deltaCoeff=M(D(alpha,M(E(2),k)),ratioCoeffR2);
 if(sign(deltaCoeff)!==-1)throw Error("unexpected correction sign d="+d);
 return {d,quarticPass:true,Hnegative:true,deltaCoeffNegative:true,
 mp:fmt(mp),mq:fmt(mq),ms:fmt(ms),c4:fmt(c4),C:fmt(C),L:fmt(L),H:fmt(H),vopt:fmt(vopt),c6:fmt(c6),k:fmt(k),q2:fmt(q2),ell:fmt(ell),
 ratioCoeffR2:fmt(ratioCoeffR2),deltaCoeff:fmt(deltaCoeff),deltaApprox:approx(deltaCoeff)};
}
const results=[1,2,3,4].map(solve);
console.log(JSON.stringify(results,null,2));
