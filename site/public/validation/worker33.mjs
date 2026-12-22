import {lines,lowerBound,decodePositions,unpack} from './audit.mjs';
function check(v,msg){if(!v)throw Error(msg)}
const integer=s=>/^\d+$/.test(s)&&Number.isSafeInteger(+s);
const chrom=s=>s.startsWith('chr')?s:'chr'+s;
const say=s=>postMessage({status:s});
async function read(url,options){
 const r=await fetch(url,{cache:'no-store',...options});
 if(!r.ok)throw Error((await r.json().catch(()=>({}))).error||'Resource unavailable (HTTP '+r.status+'). Retry later.');
 return r;
}
async function targets(text,ref){
 const sites=[],seen=new Set(),groups=new Map();
 let dup=0,roi=0;
 const root='/validation/reference/'+ref+'/';
 const meta=(await (await read(root+'meta.json')).json()).chromosomes;
 for(const [i,raw] of text.split(/\r?\n/).entries()){
  const line=raw.trim();
  if(!line||line.startsWith('#'))continue;
  if(line.length>1024)throw Error('Target line too long.');
  const f=line.split(/[\s,:]+/),c=chrom(f[0]);
  if(/^(chrom|chr|chromosome)$/i.test(f[0])&&/^(position|position_1based|pos|start|c_1based)$/i.test(f[1]))continue;
  if(f.length===6&&/^ROI$/i.test(f[4])){roi++;continue}
  const ok='Check target line '+(i+1)+'. Use a 1-based C or a two-base BED interval.';
  check([2,3,6].includes(f.length)&&integer(f[1])&&Object.hasOwn(meta,c),ok);
  if(f.length>2)check(integer(f[2])&&+f[2]===+f[1]+2&&(f.length===3||/^CpG$/i.test(f[4])),ok);
  const pos=+f[1]+(f.length>2?1:0);
  check(pos>=1&&pos<meta[c].length,ok);
  if(seen.has(c+':'+pos)){dup++;continue}
  seen.add(c+':'+pos);
  if(!groups.has(c))groups.set(c,[]);
  groups.get(c).push({i:sites.length,pos});
  sites.push([c,pos]);check(sites.length<=2500,'Use up to 2,500 distinct target sites.');
 }
 check(sites.length,'Enter CpG sites. No target rows found.');
 for(const [c,list] of groups){
  say('Checking '+ref+' CpGs on '+c+'…');
  const bytes=await unpack((await read(root+c+'.bin.gz')).body);
  const idx=decodePositions(bytes,meta[c].cpg,meta[c].length);
  list.sort((a,b)=>a.pos-b.pos);
  list.pos=list.map(t=>t.pos);
  list.dyad=new Map();
  for(const {i,pos} of list){
   check(idx[lowerBound(idx,pos-1)]===pos-1,c+':'+pos+' is not a reference CpG C on '+ref+'. Check the build, strand and coordinate convention.');
   list.dyad.set(pos,i);list.dyad.set(pos+1,i);
  }
 }
 return {sites,groups,dup,roi,meta};
}
async function measure(source,panel,ref,allowed,letter){
 const {sites,groups,meta}=panel;
 const {kind,id}=source;
 let file=source.file;
 if(kind==='none')return null;
 say('Reading '+letter+' · '+source.name+'…');
 if(kind==='full'){
  check(allowed,'Confirm server lookup before running.');
  const d=await (await read('/api/cpg-span',{method:'POST',headers:{'Content-Type':'application/json','X-cfREISD-Request':'1'},body:JSON.stringify({assembly:ref,sample_id:id,sites})})).json();
  check(d.sample_id===id&&d.assembly===ref&&d.counts?.length===sites.length&&d.counts.every(n=>Number.isSafeInteger(n)&&n>=0)&&d.fragment_count>0,'Invalid fragment summary.');
  return {name:source.name,type:'BED',counts:d.counts,rows:d.fragment_count,hash:d.bed_sha256,other:0};
 }
 if(kind==='mini'||kind==='geo'){
  check(kind!=='geo'||ref==='hg38','The plasma file uses hg38.');
  const path=kind==='mini'?'cfREISD_mini_'+ref+'.cov.gz':'GSM8645134_DNA076356.cov.gz';
  file=await (await read('/validation/'+path)).blob();
  if(kind==='geo'){
   const hash=await crypto.subtle.digest('SHA-256',await file.arrayBuffer());
   check(Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join('')==='f460b173c5114db90b36304779b38bb50b859ca8d5f23e59acd7686c9aa46ffe','Plasma file checksum mismatch.');
  }
 }
 check(file?.size,'Choose a non-empty file for '+letter+'.');
 const gzip=new Uint8Array(await file.slice(0,2).arrayBuffer());
 const data=gzip[0]===31&&gzip[1]===139?file.stream().pipeThrough(new DecompressionStream('gzip')):file.stream();
 const bed=kind==='bed';
 const counts=sites.map(()=>0),meth=sites.map(()=>0);
 let rows=0,other=0;
 for await(const line of lines(data)){
  if(!line.trim()||line.startsWith('#'))continue;
  rows++;if(rows%250000===0)say('Reading '+letter+' · '+rows.toLocaleString('en-US')+' rows…');
  const f=line.split('\t'),c=chrom(f[0]),p=+f[1],end=+f[2];
  const msg='File '+letter+', row '+rows+'. Expected '+(bed?'BED3 with 0-based start and excluded end.':'six Bismark coverage fields with identical 1-based start and end.');
  check(integer(f[1])&&integer(f[2]),msg);
  if(bed)check(f.length===3&&end>p,msg);
  else check(f.length===6&&p>=1&&p===end&&f[3].trim()!==''&&+f[3]>=0&&+f[3]<=100&&integer(f[4])&&integer(f[5])&&Number.isSafeInteger(+f[4]+ +f[5]),msg);
  if(!Object.hasOwn(meta,c)){other++;continue}
  check(end<=meta[c].length,'Position outside '+ref+' in '+letter+' at row '+rows+'.');
  const group=groups.get(c);if(!group)continue;
  if(bed){
   for(let j=lowerBound(group.pos,p+1);j<group.length&&group[j].pos<end;j++)counts[group[j].i]++;
  }else{
   const i=group.dyad.get(p);if(i===undefined)continue;
   meth[i]+=+f[4];counts[i]+=+f[4]+ +f[5];
   check(Number.isSafeInteger(counts[i]),'Read count overflow.');
  }
 }
 check(rows>other,'File '+letter+' has no canonical rows for '+ref+'.');
 return {name:source.name,type:bed?'BED':'COV',counts,meth:bed?undefined:meth,rows,other};
}
self.onmessage=async({data:{ref,text,A,B,allowed}})=>{
 try{
  check(['hg38','mm10'].includes(ref),'Invalid assembly.');
  const panel=await targets(text,ref);
  const a=await measure(A,panel,ref,allowed,'A'),b=await measure(B,panel,ref,allowed,'B');
  postMessage({result:{sites:panel.sites,dup:panel.dup,roi:panel.roi,a,b}});
 }catch(err){postMessage({error:err.message||'Input could not be read.'})}
};
