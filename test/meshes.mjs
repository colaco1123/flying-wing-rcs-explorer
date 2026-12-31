// Test geometry shared by the parity tests and the benchmark.

// Pack triangles [[a,b,c],...] (each vertex [x,y,z]) into the 13-double layout used by po.js.
export function packTriangles(tris){
  const T=new Float64Array(tris.length*13);let t=0;
  for(const [a,b,c] of tris){
    const ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],wx=c[0]-a[0],wy=c[1]-a[1],wz=c[2]-a[2];
    const nx=uy*wz-uz*wy,ny=uz*wx-ux*wz,nz=ux*wy-uy*wx,L=Math.hypot(nx,ny,nz);
    if(L<1e-14) continue;
    const o=t*13;T[o]=nx/L;T[o+1]=ny/L;T[o+2]=nz/L;
    T.set(a,o+3);T.set(b,o+6);T.set(c,o+9);T[o+12]=L/2;t++;
  }
  return T.subarray(0,t*13);
}

// Ear-clipping triangulation of a simple polygon [[x,y],...] (either winding),
// returned as counter-clockwise triangles in the z=0 plane (normals +z).
export function earClip(P){
  let area=0;for(let i=0;i<P.length;i++){const p=P[i],q=P[(i+1)%P.length];area+=p[0]*q[1]-q[0]*p[1];}
  const idx=P.map((_,i)=>i);if(area<0) idx.reverse();
  const cr=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
  const inside=(p,a,b,c)=>cr(a,b,p)>0&&cr(b,c,p)>0&&cr(c,a,p)>0;
  const out=[];let guard=0;
  while(idx.length>3&&guard++<10000){
    let cut=false;
    for(let i=0;i<idx.length;i++){
      const ia=idx[(i+idx.length-1)%idx.length],ib=idx[i],ic=idx[(i+1)%idx.length];
      const a=P[ia],b=P[ib],c=P[ic];
      if(cr(a,b,c)<=1e-15) continue;
      if(idx.some(j=>j!==ia&&j!==ib&&j!==ic&&inside(P[j],a,b,c))) continue;
      out.push([a,b,c]);idx.splice(i,1);cut=true;break;
    }
    if(!cut) throw new Error('earClip: polygon is not simple');
  }
  out.push(idx.map(i=>P[i]));
  return out.map(t=>t.map(p=>[p[0],p[1],0]));
}

// The page's default parametric planform (sawtooth trailing edge, aligned tip),
// reproduced from genHalf()/full() in index.html with b=4, sweep=33, ct=0.6, teeth=4.
export function defaultPlanform(){
  const D2R=Math.PI/180,b=4,sweep=33,ct=0.6,teeth=4;
  const t=Math.tan(sweep*D2R),tipLE=[-b*t,b];
  let yt=b-ct/t;if(yt<0.25*b) yt=0.25*b;
  const tipTE=[tipLE[0]-(b-yt)*t,yt];
  const H=[[0,0],tipLE,tipTE];
  let x=tipTE[0];const dy=yt/teeth;
  for(let i=1;i<=teeth;i++){x+=(i%2===1?1:-1)*t*dy;H.push([x,i===teeth?0:yt-i*dy]);}
  if(H[H.length-1][0]>-0.05*b) H[H.length-1][0]=-0.05*b;
  const L=H.slice(1,-1).reverse().map(p=>[p[0],-p[1]]);
  return H.concat(L);
}

// A closed, multi-part blended-wing-like body: a flattened ellipsoid centre body,
// two swept elliptic-section wing panels and a fin. nu,nv set the density.
// Returns {T,part,np,nt}. Each part is closed with outward normals. Units: metres.
export function denseAirframe(nu,nv){
  const surf=(f,nu,nv)=>{ // f(u,v), closed in u
    const out=[];
    for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){
      const a=f(i/nu,j/nv),b=f((i+1)/nu,j/nv),c=f((i+1)/nu,(j+1)/nv),d=f(i/nu,(j+1)/nv);
      out.push([a,b,c],[a,c,d]);
    }
    return out;
  };
  const cap=(f,nu,v)=>{const c=[0,0,0],r=[];for(let i=0;i<nu;i++){const p=f(i/nu,v);for(let k=0;k<3;k++)c[k]+=p[k]/nu;}
    for(let i=0;i<nu;i++)r.push([c,f((i+1)/nu,v),f(i/nu,v)]);return r;};
  const D=Math.PI/180;
  const body=(u,v)=>{const th=2*Math.PI*u,ph=Math.PI*v;return [1.2*Math.cos(ph),0.45*Math.sin(ph)*Math.cos(th),0.175*Math.sin(ph)*Math.sin(th)];};
  const wing=(u,v)=>{const th=2*Math.PI*u,y=0.35+3.2*v,ch=1.4-1.0*v,xs=-Math.tan(35*D)*(y-0.35);
    return [xs+0.5*ch*Math.cos(th)-0.2,y,0.06*ch*Math.sin(th)+Math.tan(3*D)*(y-0.35)];};
  const fin=(u,v)=>{const th=2*Math.PI*u,z=0.15+0.6*v,ch=0.6-0.3*v;return [-0.9-0.6*v+0.5*ch*Math.cos(th),0.03*ch*Math.sin(th),z];};
  const nw=Math.max(4,nv>>1),nf=Math.max(2,nv>>2);
  const right=surf(wing,nu,nw).concat(cap(wing,nu,0).map(t=>[t[0],t[2],t[1]]),cap(wing,nu,1));
  const parts=[
    surf(body,nu,nv),
    right,
    right.map(t=>[t[0],t[2],t[1]].map(p=>[p[0],-p[1],p[2]])),
    surf(fin,nu>>1,nf).concat(cap(fin,nu>>1,0).map(t=>[t[0],t[2],t[1]]),cap(fin,nu>>1,1)),
  ];
  const Ts=[],Ps=[];
  parts.forEach((tris,p)=>{
    let T=packTriangles(tris),vol=0;
    for(let o=0;o<T.length;o+=13)vol+=(T[o+3]*(T[o+7]*T[o+11]-T[o+8]*T[o+10])-T[o+4]*(T[o+6]*T[o+11]-T[o+8]*T[o+9])+T[o+5]*(T[o+6]*T[o+10]-T[o+7]*T[o+9]))/6;
    if(vol<0) T=packTriangles(tris.map(t=>[t[0],t[2],t[1]]));
    Ts.push(T);Ps.push(new Int32Array(T.length/13).fill(p));
  });
  const nt=Ts.reduce((a,T)=>a+T.length/13,0),T=new Float64Array(nt*13),part=new Int32Array(nt);
  let t=0;Ts.forEach((X,i)=>{T.set(X,t*13);part.set(Ps[i],t);t+=X.length/13;});
  return {T,part,np:parts.length,nt};
}
