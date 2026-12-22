import fs from 'node:fs';
import assert from 'node:assert/strict';
import {gunzipSync} from 'node:zlib';
import {createHash} from 'node:crypto';
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';
const src=resolve(process.argv[2]||'cloud/public');
const v=src+'/validation/',load=p=>fs.readFileSync(v+p),obj=p=>JSON.parse(load(p));
const {coverageChart,formatPercent}=await import(pathToFileURL(v+'coverage-chart.mjs'));
const {audit,decodePositions}=await import(pathToFileURL(v+'audit.mjs'));
const inputs=['hg38','mm10'],results=[];
const dir='qa_outputs/'; fs.mkdirSync(dir,{recursive:true});
let calls=[];
globalThis.self={};globalThis.fetch=async u=>{assert.match(u,/^\/validation\/reference\/(hg38|mm10)\//);calls.push(u);return new Response(fs.readFileSync(src+u))};
await import(pathToFileURL(v+'worker.mjs'));
async function run(data,assembly='hg38',depth=5,minSites=3) {
 let end;
 globalThis.postMessage=m=>{if(!m.chrom)end=m};
 await self.onmessage({data:{file:new File([data],'test.cov'),assembly,depth,minSites}});
 assert.ok(end);
 return end;
}
const srcfile=load('GSM8645134_DNA076356.cov.gz')
const known=obj('plasma-example.json');
for(const expected of known.results){
 const observed=await run(srcfile,'hg38',expected.depth,expected.minSites)
 console.log(observed)
 assert.deepEqual(observed.result,expected);
}
console.log('PASS 3 settings for the entire GEO coverage file with the real browser worker.')
