import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {audit,decodePositions,isFastqName} from '../public/validation/audit.mjs';
import {positions,parseFragments,compare} from '../public/fragment-library/digest.mjs';
const seq='CCGGAATTAATTCCGG',enz=[['MspI','C^CGG'],['MluCI','^AATT']];
assert.deepEqual(positions(seq,'^AATT'),[4,8]);
const records=parseFragments('chr1\t0\t16\t'+seq+'\nchr1\t0\t16\t'+seq);
let r=compare(records,enz,true,1,20,2);
assert.deepEqual(r.find(x=>x[0]==='MspI'),['MspI',2,1,12]);
assert.deepEqual(r.find(x=>x[0]==='MluCI'),['MluCI',2,0,4]);
const chr=new Uint32Array([0,2,8]),m={assembly:'test',chromosomes:{chr1:{cpg:3,length:20},chr2:{cpg:3,length:20}}};
assert.deepEqual(decodePositions(new Uint8Array([0,2,6]),3,20),chr);
const reg={islands:{chr1:[[0,4],[2,3]],chr2:[[0,10]]},promoters:{chr1:[[1,9],[2,10]]}};
const txt='chr1\t1\t1\t0\t0\t2\nchr1\t2\t2\t100\t3\t0\n1\t4\t4\t100\t5\t0\nchrM\t1\t1\t0\t0\t1';
r=await audit(new Blob([txt]).stream(),m,reg,()=>chr,5,2);
assert.deepEqual(r.hit,{dyads:2,islands:1,promoters:0});assert.deepEqual(r.den,{dyads:6,islands:3,promoters:2});assert.equal(r.noncanonical,1);
for(const bad of ['chr1\t0\t1\t0\t0\t5','chr1\t17\t17\t0\t0\t5'])await assert.rejects(audit(new Blob([bad]).stream(),m,reg,()=>chr,1,1));
for (const name of ['Bismark_test_data.fastq', 'reads.FQ.GZ']) assert.equal(isFastqName(name), true);
assert.equal(isFastqName('sample.cov.gz'), false);
await assert.rejects(audit(new Blob(['@read1\nACGT\n+\n!!!!']).stream(), m, reg, () => chr, 5, 3), /raw FASTQ/);

const validationDir = new URL('../public/validation/', import.meta.url);
const ref = new URL('reference/hg38/', validationDir);
const metadata = JSON.parse(readFileSync(new URL('meta.json', ref)));
const regions = JSON.parse(readFileSync(new URL('regions.json', ref)));
const mini = gunzipSync(readFileSync(new URL('cfREISD_mini_hg38.cov.gz', validationDir)));
const tested = await audit(new Blob([mini]).stream(), metadata, regions, c => {
  const chromosome = metadata.chromosomes[c];
  return decodePositions(gunzipSync(readFileSync(new URL(c + '.bin.gz', ref))), chromosome.cpg, chromosome.length);
}, 5, 3);
assert.deepEqual(tested.hit, {dyads:29, islands:2, promoters:1});
const dir=new URL('../public/fragment-library/data/',import.meta.url);
const catalog=JSON.parse(readFileSync(new URL('catalog.json',dir)));assert.equal(catalog.length,75);
const sums={hg38:0,mm10:0};const modes=new Set();
for(const f of catalog){
  const records=parseFragments(gunzipSync(readFileSync(new URL(f.sample_id+'.tsv.gz',dir))).toString());
  assert.equal(records.length,2000);sums[f.assembly]+=records.length;
  const table=compare(records,enz,true,40,220,1);assert.equal(table.length,3);assert.ok(table.some(r=>r[1]>0));
  if(!modes.has(f.assembly)){
    const all=readFileSync(new URL('../public/examples/common_enzymes.tsv',import.meta.url),'utf8').trim().split('\n').slice(1).map(s=>s.split('\t'));
    assert.equal(compare(records,all,true,100,250,2).length,190);modes.add(f.assembly);
  }
}
assert.deepEqual(sums,{hg38:84000,mm10:66000});
console.log('PASS: 75 samples, 150,000 parent fragments, 190-candidate comparisons on both builds, strand pooling, full-region denominators and input rejection.');
