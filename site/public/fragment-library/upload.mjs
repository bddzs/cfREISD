import {lines} from '../validation/audit.mjs';
export async function textStream(file){
  const magic=new Uint8Array(await file.slice(0,2).arrayBuffer());
  return magic[0]===31&&magic[1]===139?file.stream().pipeThrough(new DecompressionStream('gzip')):file.stream();
}
export async function readSample(file,meta){
  if(!file||!file.size||file.size>20*1024*1024)throw Error('Choose one nonempty sample file up to 20 MiB.');
  const data=[];let bases=0,header=true;
  for await(const line of lines(await textStream(file))){
    if(!line||line.startsWith('#'))continue;
    const [chr,s,e,dna,left,right]=line.split('\t');
    if(header&&['chrom','chr','chromosome'].includes(chr.toLowerCase())){header=false;continue;}header=false;
    const start=Number(s),end=Number(e);
    if(!Object.hasOwn(meta.chromosomes,chr)||!/^\d+$/.test(s)||!/^\d+$/.test(e)||start>=end||end>meta.chromosomes[chr].length)throw Error('Coordinate outside '+meta.assembly+' on data row '+(data.length+1)+'.');
    if(data.length>=20000||end-start>10000||(bases+=end-start)>8000000)throw Error('Interactive upload allows 20,000 fragments, 10 kb each and 8 million total fragment bases.');
    const seq=dna&&/^[ACGTRYSWKMBDHVN]+$/i.test(dna)&&dna.length===end-start?dna.toUpperCase():null;
    const flankOK=(str,len)=>typeof str==='string'&&str.length===len&&/^[ACGTRYSWKMBDHVN]*$/i.test(str);
    const hasContext=seq&&flankOK(left,Math.min(6,start))&&flankOK(right,Math.min(6,meta.chromosomes[chr].length-end));
    data.push({chr,start,end,seq,left:hasContext?left.toUpperCase():null,right:hasContext?right.toUpperCase():null});
  }
  if(!data.length)throw Error('No fragment rows found.');return data;
}
export async function localSequence(file,data,meta){
  const groups=new Map();
  data.forEach(r=>{if(!groups.has(r.chr))groups.set(r.chr,[]);groups.get(r.chr).push(r);});
  for(const rows of groups.values())rows.sort((a,b)=>a.start-b.start);
  let chr='',offset=0,next=0,active=[],rows=[];const seen=new Set();
  function endChr(){
    if(Object.hasOwn(meta.chromosomes,chr)&&offset!==meta.chromosomes[chr].length)throw Error('Reference length disagrees with '+meta.assembly+' on '+chr+'.');
  }
  for await(const line of lines(await textStream(file))){
    if(line.startsWith('>')){
      endChr();chr=line.slice(1).split(/\s/)[0];offset=0;next=0;active=[];rows=groups.get(chr)||[];
      if(seen.has(chr))throw Error('Duplicate FASTA contig '+chr);seen.add(chr);
      continue;
    }
    if(!chr||!line)continue;
    const stop=offset+line.length;
    while(next<rows.length&&rows[next].start<stop){const r=rows[next++];r.seq='';active.push(r);}
    for(const r of active)r.seq+=line.slice(Math.max(0,r.start-offset),Math.min(stop,r.end)-offset).toUpperCase();
    active=active.filter(r=>r.end>stop);offset=stop;
  }
  endChr();
  if(Object.keys(meta.chromosomes).some(c=>!seen.has(c))||data.some(r=>!r.seq||r.seq.length!==r.end-r.start))throw Error('The FASTA is missing reference chromosomes or fragment sequence.');
  return data;
}
