// po.wasm (C++) against po.js (reference). The stated tolerance is 0.01 dB
// wherever the reference is above -60 dBsm; the kernels actually agree to about
// 1e-10 dB, so a second, tight bound catches drift long before it matters.
import test from 'node:test';
import assert from 'node:assert/strict';
import * as PO from '../po.js';
import {wasmEngine,worstDb,worstRelToMax,dB} from './helpers.mjs';
import {defaultPlanform,earClip,packTriangles,denseAirframe} from './meshes.mjs';

const TOL_DB=0.01,TIGHT_DB=1e-6,D2R=Math.PI/180;
const eng=await wasmEngine();

function check(name,ref,got){
  const w=worstDb(ref,got);
  assert.ok(w<=TOL_DB,`${name}: ${w} dB`);
  assert.ok(w<=TIGHT_DB,`${name}: ${w} dB exceeds the tight bound`);
  return w;
}

test('parametric planform: plate sweep at 7200 azimuths',()=>{
  const P=defaultPlanform();
  let maxd=0;for(const p of P)maxd=Math.max(maxd,Math.abs(p[0]),Math.abs(p[1]));
  for(const f of [1,10,18]) for(const el of [0.5,5,45]){
    const lam=0.299792458/f,N=7200;
    const ref=PO.plateSweep(P,lam,el*D2R,N,maxd),got=eng.plateSweep(P,lam,el*D2R,N,maxd);
    check(`f=${f} el=${el}`,ref,got);
    // the single-angle entry point used for the edge-spike markers
    for(const az of [0,57.3,90,179.9]) check('rcs',[PO.rcs(P,lam,el*D2R,az*D2R,maxd)],[eng.rcs(P,lam,el*D2R,az*D2R,maxd)]);
  }
});

test('parametric planform as a facet mesh: 3D sweep matches the polygon result and po.js',()=>{
  const P=defaultPlanform(),T=packTriangles(earClip(P)),nt=T.length/13,part=new Int32Array(nt);
  let maxd=0;for(const p of P)maxd=Math.max(maxd,Math.abs(p[0]),Math.abs(p[1]));
  const lam=0.03,el=5*D2R,N=1440;
  const d={T,nt,lam,el,F:[1,0,0],U:[0,0,1],Rt:[0,-1,0],i0:0,i1:N,N,two:false,part,np:1};
  const js=PO.sweep3D(d),wa=eng.sweep3D(d);
  check('sweep3D planform',js.out,wa.out);
  // the 3D facet sum over the triangulation equals the 2D polygon integral
  const plate=PO.plateSweep(P,lam,el,N,maxd);
  assert.ok(worstDb(plate,wa.out)<1e-6,'facet sum vs polygon '+worstDb(plate,wa.out));
});

for(const [label,cfg] of [
  ['dense airframe, one-sided, el -5 deg, 10 GHz',{nu:64,nv:48,f:10,el:-5,two:false,F:[1,0,0],U:[0,0,1],N:720}],
  ['dense airframe, two-sided, el +20 deg, 3 GHz, rotated frame',{nu:48,nv:40,f:3,el:20,two:true,F:[0,1,0],U:[1,0,0],N:360}],
  ['dense airframe, one-sided, el +60 deg, 18 GHz',{nu:40,nv:32,f:18,el:60,two:false,F:[-1,0,0],U:[0,0,1],N:360}],
]){
  test(label,()=>{
    const m=denseAirframe(cfg.nu,cfg.nv),F=cfg.F,U=cfg.U;
    const Rt=[F[1]*U[2]-F[2]*U[1],F[2]*U[0]-F[0]*U[2],F[0]*U[1]-F[1]*U[0]];
    const d={T:m.T,nt:m.nt,lam:0.299792458/cfg.f,el:cfg.el*D2R,F,U,Rt,i0:0,i1:cfg.N,N:cfg.N,two:cfg.two,part:m.part,np:m.np};
    let pj=0,pw=0;
    const js=PO.sweep3D(d,m=>{pj+=m.p;}),wa=eng.sweep3D(d,m=>{pw+=m.p;});
    const w=check('out',js.out,wa.out);
    assert.equal(pw,pj,'progress messages');
    assert.deepEqual(Array.from(wa.cnt),Array.from(js.cnt),'sector counts');
    assert.ok(worstRelToMax(js.acc,wa.acc)<1e-9,'facet accumulators '+worstRelToMax(js.acc,wa.acc));
    assert.ok(worstRelToMax(js.pacc,wa.pacc)<1e-9,'part accumulators '+worstRelToMax(js.pacc,wa.pacc));
    // sub-range used by one worker
    const half={...d,i0:cfg.N/4,i1:cfg.N/2};
    check('sub-range',PO.sweep3D(half).out,eng.sweep3D(half).out);
    // single-angle hot-spot field
    for(const az of [0,33.3,90,200]){
      const ph=az*D2R,ce=Math.cos(d.el),se=Math.sin(d.el);
      const kk=[0,1,2].map(i=>ce*(Math.cos(ph)*F[i]+Math.sin(ph)*Rt[i])+se*U[i]);
      const a=PO.facetField(m.T,m.nt,m.part,m.np,d.lam,kk,cfg.two),b=eng.facetField(m.T,m.nt,m.part,m.np,d.lam,kk,cfg.two);
      assert.ok(worstRelToMax(a.fac,b.fac)<1e-9,'facet field at '+az);
      check('parts at '+az,a.parts,b.parts);
    }
    console.log(`  ${m.nt} facets: worst ${w.toExponential(1)} dB, peak ${Math.max(...Array.from(js.out,dB)).toFixed(2)} dBsm`);
  });
}

test('engine swaps meshes and releases per-call memory',()=>{
  const a=denseAirframe(24,16),b=denseAirframe(32,20);
  const d=(m)=>({T:m.T,nt:m.nt,lam:0.03,el:0.1,F:[1,0,0],U:[0,0,1],Rt:[0,-1,0],i0:0,i1:90,N:360,two:false,part:m.part,np:m.np});
  const r1=eng.sweep3D(d(a)),mark=eng.x.po_mark();
  for(let i=0;i<5;i++) eng.sweep3D(d(a));
  assert.equal(eng.x.po_mark(),mark,'no growth across calls on the same mesh');
  check('mesh b',PO.sweep3D(d(b)).out,eng.sweep3D(d(b)).out);
  check('back to mesh a',r1.out,eng.sweep3D(d(a)).out);
});

test('large phase arguments use the host sin/cos and still agree',()=>{
  // a facet 3 km from the origin at 18 GHz: q.r is about 2e6 rad, past the in-module reduction range
  const v=[[3000,0,0],[3000.02,0.01,0],[3000,0.02,0.005]],T=packTriangles([v]),part=new Int32Array(1);
  const d={T,nt:1,lam:0.299792458/18,el:0.3,F:[1,0,0],U:[0,0,1],Rt:[0,-1,0],i0:0,i1:360,N:360,two:true,part,np:1};
  check('far facet',PO.sweep3D(d).out,eng.sweep3D(d).out);
});
