// Keep native file dialogs and FileLists. Display the control and file status in English.
function englishFiles336(){
 const fields=[...document.querySelectorAll('input[type=file]')];
 const sync=fields.map(input=>{
   const pick=document.createElement('span'), title=document.createElement('span'), text=document.createElement('span');
   input.classList.add('native336');
   pick.className='picker336';
   title.setAttribute('role','button');
   title.textContent=input.multiple?'Choose files':'Choose file';
   const label=input.getAttribute('aria-label')||input.labels?.[0]?.textContent.trim()||'';
   title.setAttribute('aria-label',(title.textContent+' '+label).trim());
   text.setAttribute('aria-live','polite');
   text.translate=false;
   pick.append(title,text);
   input.after(pick);
   const open=e=>{e.preventDefault();if(!input.matches(":disabled")&&!input.hidden)input.click()};
   title.addEventListener('click',open);
   title.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' ')open(e)});
   const update=()=>{
     pick.hidden=input.hidden;
     title.tabIndex=input.disabled?-1:0;
     title.setAttribute('aria-disabled',String(input.disabled));
     const value=[...input.files].map(f=>f.name).join(' · ')||'No file selected';
     if(text.textContent!==value)text.textContent=value;
   };
   new MutationObserver(update).observe(input,{attributes:true,attributeFilter:['hidden','disabled']});
   update();
   return update;
 });
 for(const type of ['change','click','input','reset'])document.addEventListener(type,()=>setTimeout(()=>sync.forEach(refresh=>refresh()),0),true);
}
englishFiles336();

import {chartControls} from '../assets/research-figure.mjs';
import {fastqHelp, isFastqName} from './audit.mjs';
import {features, coverageChart, formatPercent} from './coverage-chart.mjs';
const el=id=>document.getElementById(id);
const panels=Object.keys(features);
let records=[];
function render(){
  const body=el('body');body.replaceChildren();
  for(const {sample,result:r} of records)panels.forEach(k=>{
    const tr=document.createElement('tr');
    const values=[sample,r.assembly,r.depth+' / '+r.minSites,features[k],r.hit[k],r.den[k],formatPercent(100*r.hit[k]/r.den[k])];
    for(const v of values){const cell=document.createElement('td');cell.textContent=typeof v==='number'?v.toLocaleString('en-US'):v;tr.append(cell);}body.append(tr);
  });
  el('results').hidden=!records.length;
  el('coverage-chart').innerHTML=records.length ? coverageChart(records) : '';
  el('qc').textContent=Array.from(new Set(records.map(({sample,result:r})=>sample+' · '+r.matched.toLocaleString()+' matching coverage rows, '+r.offRef.toLocaleString()+' off-reference and '+r.noncanonical.toLocaleString()+' noncanonical rows excluded'))).join(' | ');
}
function analyze(file,assembly,depth,minSites,signal,i,count){
  return new Promise((resolve,reject)=>{
    const worker=new Worker('/validation/worker.mjs',{type:'module'});
    const cancel=()=>{worker.terminate();reject(new Error('Cancelled'));};
    signal.addEventListener('abort',cancel,{once:true});
    worker.onmessage=({data})=>{
      if(data.chrom){status('Reading file '+i+' of '+count+' · '+file.name+' · '+data.chrom);return;}
      signal.removeEventListener('abort',cancel);worker.terminate();if(data.error)reject(Error(data.error));else resolve(data.result);
    };
    worker.onerror=e=>{signal.removeEventListener('abort',cancel);worker.terminate();reject(Error(e.message||'Browser worker unavailable.'));};
    worker.postMessage({file,assembly,depth,minSites});
  });
}
const controls = ['run','mini','mouse','full','example','files','clear','assembly','depth','sites','built','own'];
const geoSha = 'f460b173c5114db90b36304779b38bb50b859ca8d5f23e59acd7686c9aa46ffe';
let pending=null, isLocal=false, localRef=new URLSearchParams(location.search).get('assembly')==='mm10'?'mm10':'hg38';
function status(message,failed=false){
  el('status').textContent=message;
  el('status').classList.toggle('input-error',failed);
}
function assess(file){
  if(isFastqName(file.name))return fastqHelp;
  if(/\.zero\.cov(?:\.gz)?$/i.test(file.name))return 'Zero-based input. Select the regular one-based Bismark CpG .cov or .cov.gz file.';
  if(!/\.cov(?:\.gz)?$/i.test(file.name))return 'Choose a six-column .cov or .cov.gz file. See Input format below.';
  if(!file.size)return 'This file is empty.';
  return '';
}
function feedback(){
  const files=[...el('files').files];
  const invalid = files.find(f=>assess(f));
  el('run').disabled=!isLocal||!files.length||Boolean(invalid)||Boolean(pending);
  el('clear').disabled=!files.length||Boolean(pending);
  if(!isLocal)status('Choose a sample above. All calculations run in this tab.');
  else if(invalid)status(invalid.name+' — '+assess(invalid),true);
  else if(!files.length)status('Choose a local coverage file. No example will be substituted.');
  else status(files.length+' file(s) selected · '+localRef+'. Click Analyze files.');
}
function reset(anchor){
  if(location.hash!==anchor)history.replaceState(null,'',location.pathname+location.search+anchor);
  records=[];render();
}
function source(local){
  if(pending)return;
  isLocal=local;
  el('samples').hidden=local; el('local').hidden=!local; el('asmBox').hidden=!local;
  el('own').setAttribute('aria-pressed',String(local));el('built').setAttribute('aria-pressed',String(!local));
  if(local)el('assembly').value=localRef;
  reset(local?'#upload':'');feedback();
}
async function start(mode){
  if(pending)return;
  const upload=mode==='upload', preview=mode==='plasma', real=mode==='full';
  const ref=upload?el('assembly').value:mode==='mouse'?'mm10':'hg38';
  const depth=el('depth').valueAsNumber, minSites=el('sites').valueAsNumber;
  if(!preview&&!['depth','sites'].every(id=>el(id).reportValidity()))return status('Enter whole numbers between 1 and 100,000.',true);
  let files=[...el('files').files];
  if(upload&&(!files.length||files.some(f=>assess(f))))return feedback();
  if(!['hg38','mm10'].includes(ref))return status('Choose hg38 or mm10 for your input.',true);
  el('assembly').value=ref;
  reset(({plasma:'#example',full:'#plasma',mini:'#hg38-test',mouse:'#mm10-test',upload:'#upload'})[mode]);
  const controller=new AbortController(), signal=controller.signal;
  pending=controller;
  for(const id of controls)el(id).disabled=true;
  el('stop').hidden=false;
  let message='',failed=false;
  try{
    if(preview){
      status('Loading saved results…');
      const response=await fetch('/validation/plasma-example.json',{signal});
      if(!response.ok)throw Error('Saved results unavailable.');
      const example=await response.json();
      if(example.sourceSHA256!==geoSha)throw Error('Example file mismatch.');
      records=example.results.map(result=>({sample:example.accession+' (saved)',result}));
      message='Saved results only · GSM8645134 · 1/1, 5/3 and 10/5. Use Run full plasma sample to calculate at your settings.';
    }else{
      if(!upload){
        const link=el(real?'plasma-file':mode==='mouse'?'mouse-file':'test-file');
        status(real?'Loading the complete plasma coverage file (30.1 MiB)…':'Loading '+ref+' test coverage…');
        const res=await fetch(link.href,{signal});
        if(!res.ok)throw Error('Cannot load the selected sample. Check the site installation or choose Use my files.');
        const bytes=await res.arrayBuffer();
        if(real){
          const sha=await crypto.subtle.digest('SHA-256',bytes);
          if(bytes.byteLength!==31530704||Array.from(new Uint8Array(sha),b=>b.toString(16).padStart(2,'0')).join('')!==geoSha)
            throw Error('The plasma file failed its integrity check. No saved results were used.');
        }
        files=[new File([bytes],link.download)];
      }
      for(const [i,f] of files.entries()){
        signal.throwIfAborted();
        status('Preparing '+ref+' · '+f.name+'…');
        let result;
        try{result=await analyze(f,ref,depth,minSites,signal,i+1,files.length);}
        catch(e){throw Error(f.name+' — '+e.message);}
        if(real && (result.rows!==5230168 || result.matched!==5207951)) throw Error('Unexpected plasma row count. Verify the reference release.');
        records.push({sample:f.name,result});render();
      }
      message='Completed '+records.length+' sample(s) · '+ref+' · '+depth+' / '+minSites+' · '+(real?'5,230,168 rows recalculated.':upload?'Local files analyzed.':'Control recalculated.')+' Download results below.';
    }
  }catch(error){
    records=[];
    failed=!signal.aborted;
    message=(signal.aborted?'Analysis cancelled.':error.message||'Could not read this file.')+' No partial results shown.';
  }finally{
    pending=null;el('stop').hidden=true;
    for(const id of controls)el(id).disabled=false;
    feedback();render();status(message,failed);
  }
}
el('stop').onclick=()=>pending?.abort();
el('built').onclick=()=>source(false);
el('own').onclick=()=>source(true);
for(const [id,mode] of Object.entries({full:'full',example:'plasma',mini:'mini',mouse:'mouse',run:'upload'}))el(id).onclick=()=>start(mode);
el('clear').onclick=()=>{el('files').value='';reset('#upload');feedback();};
el('files').onchange=()=>{reset('#upload');feedback();};
el('assembly').onchange=()=>{localRef=el('assembly').value;reset('#upload');feedback();};
for(const id of ['depth','sites'])el(id).oninput=()=>{reset(isLocal?'#upload':'');feedback();};
for(const id of controls)el(id).disabled=false;
const initial=location.hash;
if(initial==='#upload'||initial==='')source(true);else feedback();
el('export').onclick=()=>{
  const rows=[['sample','assembly','min_depth','min_dyads_per_region','feature','covered','denominator','fraction','matched_rows','noncanonical_rows','off_reference_rows']];
  for(const {sample,result:r} of records)for(const k of panels)rows.push([/^[=+@−\-\s]/.test(sample)?"'"+sample:sample,r.assembly,r.depth,r.minSites,k,r.hit[k],r.den[k],r.hit[k]/r.den[k],r.matched,r.noncanonical,r.offRef]);
  const url=URL.createObjectURL(new Blob([rows.map(r=>r.map(v=>String(v).replace(/[\t\r\n]/g,' ')).join('\t')).join('\n')+'\n'],{type:'text/tab-separated-values'}));
  const a=document.createElement('a');a.href=url;a.download='bismark_coverage.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
};

chartControls(el('figures'),()=>({
  name:'cfREISD_Bismark_coverage',
  svg:el('coverage-chart').querySelector('svg').outerHTML
}));

if(initial==='#plasma')start('full');
else if(initial==='#example')start('plasma');
else if(location.hash==='#hg38-test')start('mini');
else if(location.hash==='#mm10-test')start('mouse');
