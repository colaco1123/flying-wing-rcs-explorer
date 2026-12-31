// po.js is the JavaScript solver moved out of index.html. These tests pin it to
// the copies kept in validation/ (bit-for-bit) and to analytic plate results.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import vm from 'node:vm';
import * as PO from '../po.js';
import {ROOT} from './helpers.mjs';
import {packTriangles} from './meshes.mjs';

function loadScript(file){
  const ctx={Math,Float64Array};vm.createContext(ctx);
  vm.runInContext(fs.readFileSync(path.join(ROOT,'validation',file),'utf8'),ctx);
  return ctx;
}

let seed=12345;const rnd=()=>((seed=(seed*16807)%2147483647)/2147483647)-0.5;

test('polyFT and rcs match validation/core.js exactly',()=>{
  const V=loadScript('core.js');
  for(let t=0;t<500;t++){
    const n=3+(t%6),P=Array.from({length:n},(_,i)=>{const a=2*Math.PI*i/n,r=1+0.4*rnd();return [r*Math.cos(a),r*Math.sin(a)];});
    const px=200*rnd(),py=200*rnd(),el=0.3+rnd(),phi=7*rnd();
    assert.deepEqual(PO.polyFT(P,px,py,1),Array.from(V.polyFT(P,px,py,1)));
    assert.equal(PO.rcs(P,0.03,el,phi,2),V.rcs(P,0.03,el,phi,2));
  }
});

test('triFT matches validation/core3d.js exactly',()=>{
  const V=loadScript('core3d.js');
  for(let t=0;t<500;t++){
    const T=packTriangles([[[rnd(),rnd(),rnd()],[rnd(),rnd(),rnd()],[rnd(),rnd(),rnd()]]]);
    const q=[300*rnd(),300*rnd(),300*rnd()];
    if(t%5===0) for(let k=0;k<3;k++) q[k]=50*T[k]; // specular branch
    const a=[0,0],b=[0,0];PO.triFT(T,0,...q,a);V.triFT(T,0,...q,b);
    assert.deepEqual(a,b);
  }
});

test('flat plate: broadside 4 pi A^2/lambda^2 and the sinc pattern (JavaScript solver)',()=>{
  const a=0.4,b=0.25,lam=0.03,k=2*Math.PI/lam,n=6,tris=[];
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){ // plate in the y-z plane, normal +x
    const p=(u,v)=>[0,-a/2+a*u/n,-b/2+b*v/n];
    tris.push([p(i,j),p(i+1,j),p(i+1,j+1)],[p(i,j),p(i+1,j+1),p(i,j+1)]);
  }
  const T=packTriangles(tris),nt=T.length/13,N=3600;
  const r=PO.sweep3D({T,nt,lam,el:0,F:[1,0,0],U:[0,0,1],Rt:[0,-1,0],i0:0,i1:N,N,two:false,part:new Int32Array(nt),np:1});
  const peak=4*Math.PI*(a*b)**2/lam**2;
  assert.ok(Math.abs(r.out[0]/peak-1)<1e-9);
  let worst=0;
  for(let i=0;i<N;i++){
    const phi=i*2*Math.PI/N;if(Math.cos(phi)<0.02) continue;
    const x=k*a*Math.sin(phi),s=x?Math.sin(x)/x:1,ex=peak*Math.cos(phi)**2*s*s;
    worst=Math.max(worst,Math.abs(r.out[i]-ex)/peak);
  }
  assert.ok(worst<1e-10,'sinc pattern '+worst);
});
