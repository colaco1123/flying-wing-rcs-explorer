// Loader and wrapper for po.wasm, the C++ build of the physical-optics kernels
// (sources in native/). The wrapper mirrors the po.js signatures so the page can
// use either. WasmPO and poImports are stringified into the Web Worker source,
// so they must not reference other module bindings.

export function poImports(){return {env:{sin:Math.sin,cos:Math.cos}};}

export class WasmPO{
  constructor(instance){
    this.x=instance.exports;
    this.meshT=null;this.meshPart=null;this.tPtr=0;this.partPtr=0;this.triPtr=0;this.vPtr=0;this.nv=0;
    this.base=this.x.po_mark();
  }
  f64(ptr,n){return new Float64Array(this.x.memory.buffer,ptr,n);}
  i32(ptr,n){return new Int32Array(this.x.memory.buffer,ptr,n);}
  alloc(bytes){const p=this.x.po_alloc(bytes);if(!p)throw new Error('po.wasm: out of memory');return p;}
  // Copy a mesh into linear memory once, build its shared-vertex index, and keep
  // both resident until a different mesh arrives.
  useMesh(T,part){
    if(this.meshT===T&&this.meshPart===part) return;
    this.x.po_release(this.base);this.meshT=null;
    const nt=part.length;let cap=1;while(cap<=3*nt*2)cap*=2;
    this.tPtr=this.alloc(T.length*8);this.partPtr=this.alloc(nt*4);this.triPtr=this.alloc(nt*12);
    this.vPtr=this.alloc(nt*72);const tab=this.alloc(cap*4);
    this.f64(this.tPtr,T.length).set(T);this.i32(this.partPtr,nt).set(part);
    this.nv=this.x.po_mesh_index(this.tPtr,nt,this.triPtr,this.vPtr,tab,cap);
    this.x.po_release(this.vPtr+this.nv*24); // drop the hash table and the unused tail of V
    this.meshT=T;this.meshPart=part;
  }
  // Same inputs and outputs as sweep3D in po.js. Runs in chunks of 20 azimuths so
  // progress can be posted between them, like the JavaScript version.
  sweep3D(d,post){
    const {T,nt,lam,el,F,U,Rt,i0,i1,N,two,part,np}=d,x=this.x;
    this.useMesh(T,part);
    const n=i1-i0,mark=x.po_mark();
    try{
      const fr=this.alloc(72),outP=this.alloc(n*8),accP=this.alloc(4*nt*8),paccP=this.alloc(4*np*8),cntP=this.alloc(32),scr=this.alloc((2*np+2*this.nv)*8),stp=this.alloc(this.nv*4);
      this.f64(fr,9).set([F[0],F[1],F[2],U[0],U[1],U[2],Rt[0],Rt[1],Rt[2]]);
      this.f64(accP,4*nt).fill(0);this.f64(paccP,4*np).fill(0);this.f64(cntP,4).fill(0);
      for(let i=i0;i<i1;i+=20){
        const j=Math.min(i1,i+20);
        x.po_sweep3d(this.tPtr,nt,this.triPtr,this.vPtr,this.nv,this.partPtr,np,lam,el,fr,i,j,N,two?1:0,outP+(i-i0)*8,accP,paccP,cntP,scr,stp);
        if(post&&j-i===20) post({p:20});
      }
      return {out:this.f64(outP,n).slice(),acc:this.f64(accP,4*nt).slice(),pacc:this.f64(paccP,4*np).slice(),cnt:this.f64(cntP,4).slice()};
    }finally{x.po_release(mark);}
  }
  // Same as facetField in po.js.
  facetField(T,nt,part,np,lam,kk,two){
    const x=this.x;this.useMesh(T,part);const mark=x.po_mark();
    try{
      const kp=this.alloc(24),fp=this.alloc(nt*8),pp=this.alloc(np*8),scr=this.alloc((2*np+2*this.nv)*8),stp=this.alloc(this.nv*4);
      this.f64(kp,3).set(kk);
      x.po_facet_field(this.tPtr,nt,this.triPtr,this.vPtr,this.nv,this.partPtr,np,lam,kp,two?1:0,fp,pp,scr,stp);
      return {fac:this.f64(fp,nt).slice(),parts:Array.from(this.f64(pp,np))};
    }finally{x.po_release(mark);}
  }
  // Same as plateSweep in po.js; P is an array of [x,y] vertices.
  plateSweep(P,lam,el,N,scale,out){
    const x=this.x,mark=x.po_mark();
    try{
      const pp=this.alloc(P.length*16),op=this.alloc(N*8),v=this.f64(pp,P.length*2);
      for(let i=0;i<P.length;i++){v[2*i]=P[i][0];v[2*i+1]=P[i][1];}
      x.po_plate_sweep(pp,P.length,lam,el,N,scale,op);
      out=out||new Float64Array(N);out.set(this.f64(op,N));return out;
    }finally{x.po_release(mark);}
  }
  rcs(P,lam,el,phi,scale){
    const x=this.x,mark=x.po_mark();
    try{
      const pp=this.alloc(P.length*16),v=this.f64(pp,P.length*2);
      for(let i=0;i<P.length;i++){v[2*i]=P[i][0];v[2*i+1]=P[i][1];}
      return x.po_plate_rcs(pp,P.length,lam,el,phi,scale);
    }finally{x.po_release(mark);}
  }
}

// Instantiate from bytes or a compiled module. Throws on failure.
export async function instantiatePO(src){
  const module=src instanceof WebAssembly.Module?src:await WebAssembly.compile(src);
  const instance=await WebAssembly.instantiate(module,poImports());
  return {module,engine:new WasmPO(instance)};
}

// Fetch and instantiate po.wasm. Resolves to null (never rejects) when WebAssembly
// is unavailable or the file cannot be loaded, so callers fall back to po.js.
export async function loadPO(url){
  try{
    if(typeof WebAssembly!=='object'||typeof fetch!=='function') return null;
    const res=await fetch(url);
    if(!res.ok) throw new Error(res.status+' '+res.statusText);
    const r=await instantiatePO(await res.arrayBuffer());
    // smoke check against a value the JS kernel reproduces: unit square face-on at 10 GHz
    const s=r.engine.rcs([[0,0],[1,0],[1,1],[0,1]],0.03,Math.PI/2,0,1);
    if(!(Math.abs(s/(4*Math.PI/0.0009)-1)<1e-9)) throw new Error('self-check failed');
    return r;
  }catch(e){
    if(typeof console!=='undefined') console.info('po.wasm unavailable, using the JavaScript solver:',e&&e.message||e);
    return null;
  }
}
