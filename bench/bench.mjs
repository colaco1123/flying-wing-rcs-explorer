// Full azimuth sweep on a dense synthetic airframe, po.js against po.wasm, in one
// thread of the same Node process (the page splits the same work across Web Workers).
// Usage: node bench/bench.mjs [nu nv N reps]
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import * as PO from '../po.js';
import {instantiatePO} from '../po_wasm.js';
import {denseAirframe} from '../test/meshes.mjs';

const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const [nu,nv,N,reps]=[process.argv[2]||128,process.argv[3]||96,process.argv[4]||3600,process.argv[5]||3].map(Number);
const {engine}=await instantiatePO(fs.readFileSync(path.join(root,'po.wasm')));
const m=denseAirframe(nu,nv);
const d={T:m.T,nt:m.nt,lam:0.299792458/10,el:-5*Math.PI/180,F:[1,0,0],U:[0,0,1],Rt:[0,-1,0],i0:0,i1:N,N,two:false,part:m.part,np:m.np};

// warm both paths (JIT and wasm tier-up) on a short sweep first
PO.sweep3D({...d,i1:40});engine.sweep3D({...d,i1:40});

const time=fn=>{const t0=performance.now();const r=fn();return [performance.now()-t0,r];};
const tj=[],tw=[];let rj,rw;
for(let i=0;i<reps;i++){
  let t;[t,rj]=time(()=>PO.sweep3D(d));tj.push(t);
  [t,rw]=time(()=>engine.sweep3D(d));tw.push(t);
}
const med=a=>a.slice().sort((x,y)=>x-y)[a.length>>1];
let worst=0;for(let i=0;i<N;i++){const a=10*Math.log10(rj.out[i]),b=10*Math.log10(rw.out[i]);if(a>-60)worst=Math.max(worst,Math.abs(a-b));}
const j=med(tj),w=med(tw);
console.log(`mesh: ${m.nt} facets, ${engine.nv} shared vertices, ${m.np} parts; ${N} azimuths at 10 GHz, el -5 deg, one-sided`);
console.log(`node ${process.version}, ${reps} runs each, median`);
console.log(`po.js   ${(j/1000).toFixed(2)} s  (${(j*1e6/m.nt/N).toFixed(1)} ns per facet-azimuth)`);
console.log(`po.wasm ${(w/1000).toFixed(2)} s  (${(w*1e6/m.nt/N).toFixed(1)} ns per facet-azimuth)`);
console.log(`speed-up ${(j/w).toFixed(2)}x, worst difference ${worst.toExponential(1)} dB above -60 dBsm`);
