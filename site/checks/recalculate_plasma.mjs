import {createReadStream,readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {Readable} from 'node:stream';
import {createGunzip,gunzipSync} from 'node:zlib';
import assert from 'node:assert/strict';
import {decodePositions,audit} from '../public/validation/audit.mjs';
const fname=process.argv[2];if(!fname)throw Error('Usage: node checks/recalculate_plasma.mjs GSM8645134_DNA076356.cov.gz');
const ref=new URL('../public/validation/reference/hg38/',import.meta.url);
const json=(base,name)=>JSON.parse(readFileSync(new URL(name,base),'utf8'));
const example=json(import.meta.url,'../public/validation/plasma-example.json');
const hash=createHash('sha256');for await(const buf of createReadStream(fname))hash.update(buf);
assert.equal(hash.digest('hex'),example.sourceSHA256,'GEO coverage checksum');
const meta=json(ref,'meta.json'),regions=json(ref,'regions.json');
function chrom(c){return decodePositions(gunzipSync(readFileSync(new URL(c+'.bin.gz',ref))),meta.chromosomes[c].cpg,meta.chromosomes[c].length);}
for(const expected of example.results){
  const stream=Readable.toWeb(createReadStream(fname).pipe(createGunzip()));
  const result=await audit(stream,meta,regions,chrom,expected.depth,expected.minSites);
  assert.deepEqual(result,expected);console.log(JSON.stringify(result));
}
