// Physical-optics RCS kernels in plain JavaScript.
// This is the reference implementation: the WebAssembly build in native/ must
// reproduce these results (see test/parity.test.mjs). The page imports it as an
// ES module, and triFT/sweep3D are also stringified into the Web Worker source,
// so they must stay self-contained (no references to other module bindings).

/* ---------- physics core: 2D plate (verified against analytic rectangle and brute-force triangle) ---------- */
export function polyArea(P){let a=0;for(let i=0;i<P.length;i++){const p=P[i],q=P[(i+1)%P.length];a+=p[0]*q[1]-q[0]*p[1];}return a/2;}
export function polyFT(P,px,py,scale){
  const p2=px*px+py*py;
  if(p2*scale*scale<1e-10) return [polyArea(P),0];
  let tr=0,ti=0;
  for(let i=0;i<P.length;i++){
    const a=P[i],b=P[(i+1)%P.length];
    const ax=b[0]-a[0],ay=b[1]-a[1];
    if(ax===0&&ay===0) continue;
    const cx=(a[0]+b[0])/2,cy=(a[1]+b[1])/2;
    const s=px*ay-py*ax,u=(px*ax+py*ay)/2;
    const sc=Math.abs(u)<1e-9?1:Math.sin(u)/u;
    const arg=px*cx+py*cy,m=s*sc;
    tr+=m*Math.cos(arg);ti+=m*Math.sin(arg);
  }
  return [ti/p2,-tr/p2];
}
export function rcs(P,lambda,el,phi,scale){
  const k=2*Math.PI/lambda,c=2*k*Math.cos(el);
  const F=polyFT(P,c*Math.cos(phi),c*Math.sin(phi),scale);
  const s=Math.sin(el);
  return 4*Math.PI/(lambda*lambda)*s*s*(F[0]*F[0]+F[1]*F[1]);
}
/* ---------- physics core: 3D facets (phase-verified against brute force) ---------- */
// T per triangle, 13 values: nx,ny,nz, x0,y0,z0, x1,y1,z1, x2,y2,z2, area
export function triFT(T,o,qx,qy,qz,out){
  const nx=T[o],ny=T[o+1],nz=T[o+2];
  const qn=qx*nx+qy*ny+qz*nz,qq=qx*qx+qy*qy+qz*qz,p2=qq-qn*qn,A=T[o+12];
  if(p2<1e-10*qq+1e-14){
    const cx=(T[o+3]+T[o+6]+T[o+9])/3,cy=(T[o+4]+T[o+7]+T[o+10])/3,cz=(T[o+5]+T[o+8]+T[o+11])/3;
    const ar=qx*cx+qy*cy+qz*cz;out[0]=A*Math.cos(ar);out[1]=A*Math.sin(ar);return;
  }
  let tr=0,ti=0;
  for(let e=0;e<3;e++){
    const a=o+3+3*e,b=o+3+3*((e+1)%3);
    const ax=T[b]-T[a],ay=T[b+1]-T[a+1],az=T[b+2]-T[a+2];
    const s=nx*(qy*az-qz*ay)+ny*(qz*ax-qx*az)+nz*(qx*ay-qy*ax);
    const u=(qx*ax+qy*ay+qz*az)/2;
    const sc=Math.abs(u)<1e-9?1:Math.sin(u)/u;
    const arg=(qx*(T[a]+T[b])+qy*(T[a+1]+T[b+1])+qz*(T[a+2]+T[b+2]))/2;
    const m=s*sc;tr+=m*Math.cos(arg);ti+=m*Math.sin(arg);
  }
  out[0]=ti/p2;out[1]=-tr/p2;
}
export function sweep3D(d,post){
  // Returns backscatter per angle plus hot-spot accumulators.
  // acc[s*nt+t]: facet backscattered power per unit area |c_t|^2/A_t summed over sector s (0 nose ±30, 1 beam, 2 tail, 3 all)
  // pacc[s*np+p]: |coherent sum over part p|^2 summed over sector s
  const {T,nt,lam,el,F,U,Rt,i0,i1,N,two,part,np}=d;
  const k=2*Math.PI/lam,ce=Math.cos(el),se=Math.sin(el),out=new Float64Array(i1-i0),tmp=[0,0];
  const acc=new Float64Array(4*nt),pacc=new Float64Array(4*np),cnt=new Float64Array(4),pre=new Float64Array(np),pim=new Float64Array(np);
  for(let i=i0;i<i1;i++){
    const az=i*360/N,ph=i*2*Math.PI/N,c=Math.cos(ph),s=Math.sin(ph);
    const sec=(az<=30||az>=330)?0:((az>=60&&az<=120)||(az>=240&&az<=300))?1:(az>=150&&az<=210)?2:-1;
    const kx=ce*(c*F[0]+s*Rt[0])+se*U[0],ky=ce*(c*F[1]+s*Rt[1])+se*U[1],kz=ce*(c*F[2]+s*Rt[2])+se*U[2];
    const qx=2*k*kx,qy=2*k*ky,qz=2*k*kz;let re=0,im=0;
    for(let t=0;t<nt;t++){
      const o=t*13;let nk=T[o]*kx+T[o+1]*ky+T[o+2]*kz;
      if(nk<=0){if(!two)continue;nk=-nk;if(nk===0)continue;}
      triFT(T,o,qx,qy,qz,tmp);
      const cr=nk*tmp[0],ci=nk*tmp[1];re+=cr;im+=ci;
      const e=(cr*cr+ci*ci)/T[o+12];
      acc[3*nt+t]+=e;if(sec>=0)acc[sec*nt+t]+=e;
      const p=part[t];pre[p]+=cr;pim[p]+=ci;
    }
    for(let p=0;p<np;p++){const e=pre[p]*pre[p]+pim[p]*pim[p];pacc[3*np+p]+=e;if(sec>=0)pacc[sec*np+p]+=e;pre[p]=0;pim[p]=0;}
    cnt[3]++;if(sec>=0)cnt[sec]++;
    out[i-i0]=4*Math.PI/(lam*lam)*(re*re+im*im);
    if(post&&(i-i0)%20===19) post({p:20});
  }
  return {out,acc,pacc,cnt};
}

// Uniform azimuth sweep over a flat planform at fixed elevation (parametric mode).
export function plateSweep(P,lam,el,N,scale,out){
  out=out||new Float64Array(N);
  for(let i=0;i<N;i++) out[i]=rcs(P,lam,el,i*2*Math.PI/N,scale);
  return out;
}
// Single-angle facet field density |c_t|^2/A_t and per-part RCS for look direction kk (unit vector).
export function facetField(T,nt,part,np,lam,kk,two){
  const k=2*Math.PI/lam,tmp=[0,0];
  const out=new Float64Array(nt),pre=new Float64Array(np),pim=new Float64Array(np);
  for(let t=0;t<nt;t++){const o=t*13;let nk=T[o]*kk[0]+T[o+1]*kk[1]+T[o+2]*kk[2];if(nk<=0){if(!two)continue;nk=-nk;}
    triFT(T,o,2*k*kk[0],2*k*kk[1],2*k*kk[2],tmp);const cr=nk*tmp[0],ci=nk*tmp[1];out[t]=(cr*cr+ci*ci)/T[o+12];const p=part[t];pre[p]+=cr;pim[p]+=ci;}
  const parts=Array.from(pre,(r,p)=>4*Math.PI/(lam*lam)*(r*r+pim[p]*pim[p]));
  return {fac:out,parts};
}
