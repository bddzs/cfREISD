export const fastqHelp = 'This is a raw FASTQ read file. Run Bismark alignment and methylation extraction first, then choose the resulting .cov or .cov.gz file. To test this page now, click Run hg38 test file.';
export function isFastqName(name) {
  return /\.(?:fastq|fq)(?:\.(?:gz|bgz))?$/i.test(name);
}

export function lowerBound(a,x) {
  let lo=0,hi=a.length;
  while(lo<hi){const mid=(lo+hi)>>>1;if(a[mid]<x)lo=mid+1;else hi=mid;}
  return lo;
}
export function decodePositions(bytes,count,length){
  const pos=new Uint32Array(count);
  let value=0,shift=0,last=0,index=0;
  for(const b of bytes){
    value+=(b&127)*2**shift;
    if(b>=128){shift+=7;if(shift>28)throw Error('Invalid reference index.');continue;}
    if(index>=count||(index&&value<2)||last+value+1>=length)throw Error('Invalid CpG positions.');
    last+=value;pos[index++]=last;value=0;shift=0;
  }
  if(index!==count||shift)throw Error('Incomplete reference index.');
  return pos;
}
export async function* lines(stream){
  const reader=stream.pipeThrough(new TextDecoderStream()).getReader();
  let tail='';
  try{for(;;){
    const {done,value}=await reader.read();
    if(done)break;
    const parts=(tail+value).split('\n');tail=parts.pop();
    if(tail.length>100000)throw Error('Invalid coverage line.');
    for(const p of parts)yield p.trimEnd();
  }if(tail)yield tail.trimEnd();}finally{reader.releaseLock();}
}
export async function unpack(stream){
  const bytes=new Uint8Array(await new Response(stream).arrayBuffer());
  if(bytes[0]===31&&bytes[1]===139)return new Uint8Array(await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
  return bytes;
}
export async function audit(stream,meta,regions,readChrom,depth,minSites,progress=()=>{}){
  if(!Number.isSafeInteger(depth)||depth<1||depth>100000||!Number.isSafeInteger(minSites)||minSites<1||minSites>100000)throw Error('Thresholds must be positive integers (up to 100,000).');
  const den={dyads:0,islands:0,promoters:0},hit={dyads:0,islands:0,promoters:0};
  for(const [c,m] of Object.entries(meta.chromosomes)){
    den.dyads+=m.cpg; for(const k of ['islands','promoters'])den[k]+=(regions[k][c]||[]).length;
  }
  const finished=new Set();let chrom='',pos,counts,rows=0,skipped=0,matched=0,offRef=0,outside=0;
  function finish(){
    if(!chrom)return;
    const prefix=new Uint32Array(pos.length+1);
    for(let i=0;i<pos.length;i++)prefix[i+1]=prefix[i]+(counts[i]>=depth?1:0);
    hit.dyads+=prefix[pos.length];
    for(const k of ['islands','promoters'])for(const [a,b] of regions[k][chrom]||[]){
      if(prefix[lowerBound(pos,b-1)]-prefix[lowerBound(pos,a)]>=minSites)hit[k]++;
    }
    finished.add(chrom);
  }
  for await(const line of lines(stream)){
    if(!line.trim()||line.startsWith('#'))continue;
    if (!rows && line.startsWith('@')) throw Error(fastqHelp);
    rows++;
    const f=line.split('\t');
    if(f.length!==6||!/^\d+$/.test(f[1])||!/^\d+$/.test(f[2])||Number(f[1])<1||+f[1]!==+f[2]||
       !/^\d+$/.test(f[4])||!/^\d+$/.test(f[5])||!f[3].trim()||!Number.isFinite(+f[3])||+f[3]<0||+f[3]>100)
      throw Error('Row '+rows+' must contain six Bismark CpG coverage fields with identical 1-based start/end.');
    const c=f[0].startsWith('chr')?f[0]:'chr'+f[0],d=Number(f[4])+Number(f[5]);
    if(!Number.isSafeInteger(d))throw Error('Invalid read count at row '+rows+'.');
    if(!Object.hasOwn(meta.chromosomes,c)){skipped++;continue;}
    if(chrom!==c){
      finish();if(finished.has(c))throw Error('Coverage rows must be grouped by chromosome. Sort by chromosome and position.');
      chrom=c;progress(c);pos=await readChrom(c);counts=new Uint32Array(pos.length);
    }
    const p=Number(f[1])-1;
    if(p>=meta.chromosomes[c].length){outside++;continue;}
    let i=lowerBound(pos,p);
    if(pos[i]!==p){if(i===0||pos[i-1]!==p-1){offRef++;continue;}i--;}
    counts[i]=Math.min(depth,counts[i]+d);matched++;
  }
  finish();
  if(!matched||outside||offRef/(matched+offRef)>0.01)throw Error('Reference mismatch or non-CpG input: '+matched+' matching rows, '+offRef+' outside CpG dyads and '+outside+' out of bounds. Check the assembly and extraction settings.');
  return {assembly:meta.assembly,depth,minSites,rows,matched,offRef,noncanonical:skipped,hit,den};
}
