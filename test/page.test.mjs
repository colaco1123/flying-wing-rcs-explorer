// Smoke test of index.html without a browser: the page's module script runs
// against a minimal DOM stub, with fetch serving files from the repo the way
// `python3 -m http.server` would. It checks that the script starts without
// exceptions or console errors, picks up po.wasm, falls back to po.js when the
// file is missing, and that the STEP-mode solve and hot-spot paths run.
// WebGL, canvas pixels, Web Workers and browser layout are not exercised here.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import {pathToFileURL} from 'node:url';
import * as PO from '../po.js';
import {ROOT,worstDb,worstRelToMax} from './helpers.mjs';
import {denseAirframe} from './meshes.mjs';

const html=fs.readFileSync(path.join(ROOT,'index.html'),'utf8');

test('index.html references only files that exist in the repo',()=>{
  const refs=[...html.matchAll(/(?:src|href)="([^"#:]+)"/g)].map(m=>m[1]);
  const mods=[...html.matchAll(/from '\.\/([^']+)'/g)].map(m=>m[1]);
  for(const f of [...refs,...mods,'po.wasm']) assert.ok(fs.existsSync(path.join(ROOT,f)),f);
  assert.ok(mods.includes('po.js')&&mods.includes('po_wasm.js'));
});

// ---- DOM stub ----
function ctx2d(){
  const fns={measureText:()=>({width:10}),createLinearGradient:()=>({addColorStop(){}}),getImageData:()=>({data:[]})};
  return new Proxy({},{get:(t,k)=>k in t?t[k]:(fns[k]||(()=>{})),set:(t,k,v)=>{t[k]=v;return true;}});
}
function el(tag='div'){
  const store={tagName:tag,style:{},dataset:{},children:[],hidden:false,value:'',textContent:'',innerHTML:'',width:600,height:400,
    classList:{toggle(){},add(){},remove(){},contains:()=>false}};
  const methods={
    getBoundingClientRect:()=>({width:600,height:400,left:0,top:0,right:600,bottom:400}),
    getContext:()=>ctx2d(),querySelectorAll:()=>[],querySelector:()=>el(),
    appendChild:c=>{store.children.push(c);return c;},removeChild:()=>{},
    addEventListener(){},removeEventListener(){},setPointerCapture(){},releasePointerCapture(){},focus(){},click(){}
  };
  return new Proxy(store,{get:(t,k)=>k in t?t[k]:methods[k],set:(t,k,v)=>{t[k]=v;return true;}});
}

async function runPage({wasmMissing=false}={}){
  const errors=[],warnings=[],fetched=[],els=new Map();
  const g=globalThis,saved={};
  const doc={
    documentElement:el('html'),head:el('head'),body:el('body'),activeElement:null,
    getElementById:id=>{if(!els.has(id))els.set(id,el());return els.get(id);},
    createElement:t=>el(t),querySelectorAll:()=>[],querySelector:()=>null,addEventListener(){},
  };
  const env={
    document:doc,window:{devicePixelRatio:1,addEventListener(){},removeEventListener(){}},
    getComputedStyle:()=>({getPropertyValue:()=>''}),
    matchMedia:()=>({matches:false,addEventListener(){}}),
    requestAnimationFrame:cb=>setTimeout(()=>cb(performance.now()),0),
    MutationObserver:class{observe(){}disconnect(){}},
    ResizeObserver:class{observe(){}disconnect(){}},
    devicePixelRatio:1,
    fetch:async url=>{
      fetched.push(String(url));
      const f=path.join(ROOT,String(url));
      if(wasmMissing&&String(url).endsWith('.wasm')||!fs.existsSync(f)) return {ok:false,status:404,statusText:'File not found'};
      return {ok:true,status:200,arrayBuffer:async()=>{const b=fs.readFileSync(f);return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);}};
    },
  };
  for(const k of Object.keys(env)){saved[k]=Object.getOwnPropertyDescriptor(g,k);Object.defineProperty(g,k,{value:env[k],configurable:true,writable:true});}
  const ce=console.error,cw=console.warn,ci=console.info;
  console.error=(...a)=>errors.push(a.join(' '));console.warn=(...a)=>warnings.push(a.join(' '));console.info=()=>{};
  const onRej=e=>errors.push('unhandled rejection: '+(e&&e.stack||e));
  process.on('unhandledRejection',onRej);
  const restore=()=>{
    process.off('unhandledRejection',onRej);
    console.error=ce;console.warn=cw;console.info=ci;
    for(const k of Object.keys(env)){if(saved[k])Object.defineProperty(g,k,saved[k]);else delete g[k];}
  };
  try{
    const m=html.match(/<script type="module">([\s\S]*?)<\/script>/);
    assert.ok(m,'module script present');
    let src=m[1].replace(/from '\.\/([^']+)'/g,(_,f)=>`from '${pathToFileURL(path.join(ROOT,f)).href}'`);
    // test-only handle on module state
    src+='\nglobalThis.__page={get R(){return R;},get WPO(){return WPO;},set MESH(m){MESH=m;},get MESH(){return MESH;},S,HS,computeParam,runSolve,facetsAt,drawAll,update};\n';
    const tmp=path.join(fs.mkdtempSync(path.join(os.tmpdir(),'rcs-page-')),'page.mjs');
    fs.writeFileSync(tmp,src);
    await import(pathToFileURL(tmp).href);
    const page=g.__page;
    for(let i=0;i<200&&!page.WPO&&!wasmMissing&&fetched.length<1;i++) await new Promise(r=>setTimeout(r,10));
    for(let i=0;i<200&&!page.WPO&&!wasmMissing;i++) await new Promise(r=>setTimeout(r,10));
    await new Promise(r=>setTimeout(r,50));
    return {page,errors,warnings,fetched,restore};
  }catch(e){restore();throw e;}
}

test('page starts, loads po.wasm and uses it for both modes',async()=>{
  const {page,errors,warnings,fetched,restore}=await runPage();
  try{
  assert.deepEqual(errors,[],'console errors');
  assert.deepEqual(warnings,[],'console warnings');
  assert.ok(fetched.includes('po.wasm'),'fetched po.wasm by relative path');
  assert.ok(page.WPO&&page.WPO.engine,'WebAssembly engine active');
  // parametric mode: the first render ran on po.js before po.wasm resolved; recompute on wasm and compare
  assert.equal(page.R.mode,'param');
  const jsUni=page.R.uni.slice();
  page.computeParam();
  assert.ok(worstDb(jsUni,page.R.uni)<0.01);
  // STEP mode on a synthetic mesh: Worker is undefined in node, so runSolve takes its main-thread path
  const m=denseAirframe(32,24);
  page.S.mode='step';page.S.N3=360;
  page.MESH={T:m.T,nt:m.nt,part:m.part,np:m.np,names:['body','right wing','left wing','fin'],mn:[-2,-4,-1],mx:[2,4,1],ext:[2.4,7,0.8],name:'synthetic',area:1,thin:false};
  page.runSolve();
  assert.equal(page.R.mode,'step');
  const {F,U,Rt}=page.R.frame;
  const ref=PO.sweep3D({T:m.T,nt:m.nt,lam:page.R.lam,el:page.R.el,F,U,Rt,i0:0,i1:360,N:360,two:page.S.two,part:m.part,np:m.np});
  assert.ok(worstDb(ref.out,page.R.uni)<0.01,'step sweep matches po.js');
  assert.ok(worstRelToMax(ref.acc,page.R.hs.acc)<1e-9,'hot-spot accumulators match po.js');
  const fa=page.facetsAt(45);
  assert.equal(fa.fac.length,m.nt);
  page.HS.mode='angle';page.drawAll();
  assert.deepEqual(errors,[],'console errors after STEP solve');
  }finally{restore();}
});

test('page falls back to po.js when po.wasm cannot be loaded',async()=>{
  const {page,errors,warnings,restore}=await runPage({wasmMissing:true});
  try{
  assert.deepEqual(errors,[]);
  assert.deepEqual(warnings,[]);
  assert.equal(page.WPO,null);
  assert.equal(page.R.mode,'param');
  const m=denseAirframe(16,12);
  page.S.mode='step';page.S.N3=180;
  page.MESH={T:m.T,nt:m.nt,part:m.part,np:m.np,names:['a','b','c','d'],mn:[0,0,0],mx:[1,1,1],ext:[2.4,7,0.8],name:'synthetic',area:1,thin:false};
  page.runSolve();
  assert.equal(page.R.mode,'step');
  assert.deepEqual(errors,[]);
  }finally{restore();}
});
