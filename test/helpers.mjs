import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {instantiatePO} from '../po_wasm.js';

export const ROOT=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');

// Engine from the committed po.wasm, or from PO_WASM when CI points at a fresh build.
export async function wasmEngine(){
  const file=process.env.PO_WASM?path.resolve(process.env.PO_WASM):path.join(ROOT,'po.wasm');
  return (await instantiatePO(fs.readFileSync(file))).engine;
}

export const dB=v=>10*Math.log10(v+1e-30);

// Largest |dB difference| over samples where the reference is above floorDb.
export function worstDb(ref,got,floorDb=-60){
  let w=0;
  for(let i=0;i<ref.length;i++) if(dB(ref[i])>floorDb) w=Math.max(w,Math.abs(dB(ref[i])-dB(got[i])));
  return w;
}

// Largest |a-b| relative to max|a| (for accumulators whose small entries do not matter on their own).
export function worstRelToMax(a,b){
  let m=0,w=0;
  for(let i=0;i<a.length;i++) m=Math.max(m,Math.abs(a[i]));
  for(let i=0;i<a.length;i++) w=Math.max(w,Math.abs(a[i]-b[i]));
  return m?w/m:w;
}
