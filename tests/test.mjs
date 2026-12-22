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
let summary=['sample\tassembly\tmin_depth\tmin_dyads_per_region\tfeature\tcovered\tdenominator\tfraction\tmatched_rows\tnoncanonical_rows\toff_reference_rows'];
for(let a of inputs){
 const name='cfREISD_mini_'+a+'.cov.gz', file=load(name);
 const {result:r}=await run(file,a),plain=await run(gunzipSync(file),a);
 assert.deepEqual(plain.result,r);
 const human=a==='hg38';
 assert.deepEqual(Object.values(r.hit),human?[29,2,1]:[6,1,1]);assert.deepEqual(Object.values(r.den),human?[29401360,27949,20084]:[21867550,16009,21846]);
 assert.deepEqual([r.matched,r.offRef,r.noncanonical],[human?37:8,0,0]);
 const {result:t}=await run(file,a,6,3);
 for(const k in r.hit) {assert(t.hit[k]<=r.hit[k]);summary.push([name,a,5,3,k,r.hit[k],r.den[k],r.hit[k]/r.den[k],r.matched,r.noncanonical,r.offRef].join('\t'))}
 const record={sample:name,result:r};results.push(record);const svg=coverageChart([record]);assert(svg.includes('Gene promoters')&&svg.includes(formatPercent(100*r.hit.dyads/r.den.dyads)));
 fs.writeFileSync(dir+a+'.svg',svg);
 const wrong=await run(file,human?'mm10':'hg38');assert.match(wrong.error,/mismatch/);
 console.log('PASS',a,r,'depth 6',t.hit);
 const ref='reference/'+a+'/';const meta=obj(ref+'meta.json');
 for(const [c,m] of Object.entries(meta.chromosomes)){
 let b=load(ref+c+'.bin.gz'); assert.equal(createHash('sha256').update(b).digest('hex'),m.sha256);
 let p=decodePositions(gunzipSync(b),m.cpg,m.length);assert.equal(p.length,m.cpg);
 }
 console.log('PASS reference index',a,Object.keys(meta.chromosomes).length);
}
for(const [x,err] of [['@FASTQ\nTT\n+\n!!',/raw FASTQ/],['chr1\t0\t1\t0\t0\t5',/1-based/],['chr1\t1\t1\t50',/six/],['chr1\t999999999\t999999999\t0\t0\t5',/out of bounds/]])assert.match((await run(x)).error,err);
assert.match((await run('','hg38',0,3)).error,/Thresholds/);
const heat=coverageChart([...results,...results]);assert(heat.includes('Coverage across samples'));
const plasma=obj('plasma-example.json');assert(coverageChart(plasma.results.map(result=>({sample:plasma.accession,result}))).includes('linear color scale'));
fs.writeFileSync(dir+'example-coverage.tsv',summary.join('\n')+'\n'); console.log('PASS raw FASTQ, format, swapped assembly, bounds, threshold, plasma, chart, heatmap, TSV checks');
