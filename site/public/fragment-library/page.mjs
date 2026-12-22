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

import {readSample,localSequence} from './upload.mjs';
import {chartControls} from '../assets/research-figure.mjs';
import {parseFragments,compare} from './digest.mjs';
import {unpack} from '/validation/audit.mjs';
const el=id=>document.getElementById(id);let catalog=[],enzymes=[],table=[],runMeta=[],revision=0;
async function fetchOK(path,options){const r=await fetch(path,options);if(!r.ok){let msg='Request failed (HTTP '+r.status+').';try{msg=(await r.json()).error||msg;}catch{}throw Error(msg);}return r;}
function option(select,v,label){select.add(new Option(label,v));}
const params = new URLSearchParams(location.search);
const inputMode = () => document.querySelector('input[name="input-mode"]:checked').value;
function samples(){
  const members=catalog.filter(r=>r.assembly===el('asm').value && r.group===el('group').value);
  el('sample').replaceChildren();
  for(const r of members)option(el('sample'),r.sample_id,r.sample_id);
  update();
}
function groups(requested){
  el('group').replaceChildren();const seen=new Set();
  for(const r of catalog.filter(r=>r.assembly===el('asm').value).sort((a,b)=>a.label.localeCompare(b.label))){
    if(!seen.has(r.group)){option(el('group'),r.group,r.label+' · '+r.study);seen.add(r.group);}
  }
  const gastric = catalog.find(r => r.sample_id === 'EE87893' && r.assembly === el('asm').value);
  if (gastric) el('group').value=gastric.group;
  const member=catalog.find(r=>r.sample_id===requested && r.assembly===el('asm').value);
  if(member) el('group').value=member.group;
  samples();
  if(member){el('sample').value=member.sample_id;update();}
}
function row(){return catalog.find(r=>r.assembly===el('asm').value && r.group===el('group').value && r.sample_id===el('sample').value);}
function update(){
  revision++;
  const r=row(),custom=inputMode()==='custom';el('out').hidden=true;el('job').textContent='';el('status').textContent='';
  for(const node of document.querySelectorAll('.library-only'))node.hidden=custom;
  el('upload-box').hidden=!custom;el('bed').hidden=custom;
  el('targets').href='/fragment-library/'+el('asm').value+'_targets.tsv';
  el('source').textContent=custom?'Select one fragment file matching the chosen assembly.':r ? r.source+' · '+r.study+' · 2,000 fragments · '+r.label : 'No built-in sample is available for this assembly. Choose Upload my sample to use a local file.';
  const assembly = el('asm').value;
  el('v5').disabled = !custom && !r;
  el('sim').disabled = !enzymes.length || (!custom && !r);
  el('liveNote').textContent = custom
    ? 'Submit the uploaded coordinates to the private '+assembly+' V5 job. Use targets for the same assembly.'
    : 'Submit the 2,000-fragment '+assembly+' example to V5. Select a full processed library on the main Analyze page to use the complete sample.';
}
function sampleName(){return inputMode()==='custom'?'uploaded_sample':row().sample_id;}
async function records(r,needSequence=true){
  if(inputMode()==='custom'){
    const assembly=el('asm').value,meta=await(await fetchOK('/validation/reference/'+assembly+'/meta.json')).json();
    const data=await readSample(el('custom').files[0],meta);
    if(!needSequence||data.every(x=>x.seq&&x.left!==null))return data;
    const padded=data.map(x=>({chr:x.chr,start:Math.max(0,x.start-6),end:Math.min(meta.chromosomes[x.chr].length,x.end+6)}));
    if(el('ref-mode').value==='cloud'){
      const res=await fetchOK('/api/reference',{method:'POST',headers:{'Content-Type':'application/json','X-cfREISD-Request':'1'},body:JSON.stringify({assembly,intervals:padded.map(x=>[x.chr,x.start,x.end])})});
      const {sequences}=await res.json();padded.forEach((x,i)=>x.seq=sequences[i]);
    }else{
      const file=el('user-ref').files[0];if(!file)throw Error('For coordinate-only input, choose a matching assembly FASTA or supply DNA and flanking bases in columns 4–6.');
      await localSequence(file,padded,meta);
    }
    data.forEach((x,i)=>{const p=padded[i],a=x.start-p.start,b=x.end-p.start;x.seq=p.seq.slice(a,b);x.left=p.seq.slice(0,a);x.right=p.seq.slice(b);});return data;
  }
  if(!r)throw Error('Select a built-in sample first.');
  const response=await fetchOK('/fragment-library/data/'+r.sample_id+'.tsv.gz');
  const records=parseFragments(new TextDecoder().decode(await unpack(response.body)));
  if(records.length!==Number(r.fragment_count||2000))throw Error('Sample count does not match its manifest.');
  return records;
}
function bed(data){return data.map(r=>[r.chr,r.start,r.end].join('\t')).join('\n')+'\n';}
function download(name,text){const a=document.createElement('a'),url=URL.createObjectURL(new Blob([text],{type:'text/tab-separated-values'}));a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
el('bed').onclick=async e=>{e.preventDefault();const r=row();try{download(r.sample_id+'.bed',bed(await records(r)));}catch(e){el('status').textContent=e.message;}};
el('sim').onclick=async()=>{
  const r=row(),version=++revision;el('out').hidden=true;
  try{
    const lo=el('lo').valueAsNumber,hi=el('hi').valueAsNumber,ends=+el('ends').value,pair=el('mode').value==='pair';
    if(!(Number.isInteger(lo)&&Number.isInteger(hi)&&lo>=1&&hi>=lo))throw Error('Enter a valid inclusive size window.');
    el('status').textContent='Reading fragment sequences…';const data=await records(r);
    if(version!==revision)return;table=compare(data,enzymes,pair,lo,hi,ends);runMeta=[sampleName(),el('asm').value,lo,hi,ends];
    const body=el('body');body.replaceChildren();
    for(const values of table){const tr=document.createElement('tr');for(const v of values){const cell=document.createElement('td');cell.textContent=v;tr.append(cell);}body.append(tr);}
    el('status').textContent=data.length.toLocaleString()+' parent fragments · '+table.length+' candidates';el('out').hidden=false;
  }catch(e){if(version===revision)el('status').textContent=e.message;}
};
el('export').onclick=()=>download('fragment_coverage.tsv',['sample\tassembly\tmin_bp\tmax_bp\trequired_cut_ends\tenzyme\tretained_fragments\tcovered_CpG_dyads\tcovered_bp',...table.map(values=>[...runMeta,...values].join('\t'))].join('\n')+'\n');
el('v5').onclick=async()=>{
  const r=row(),assembly=el('asm').value,name=sampleName(),version=revision;
  if(!['hg38','mm10'].includes(assembly))return;
  el('v5').disabled=true;
  try{
    if(!el('agree').checked)throw Error('Confirm permission to submit this sample.');
    const weights=['wglobal','wtarget','wroi'].map(id=>el(id).valueAsNumber);
    if(!weights.every(v=>Number.isFinite(v)&&v>=0&&v<=1)||Math.abs(weights.reduce((a,b)=>a+b,0)-1)>1e-7)throw Error('Weights must sum to 1.');
    const lo=el('lo').valueAsNumber,hi=el('hi').valueAsNumber;
    if(!Number.isInteger(lo)||!Number.isInteger(hi)||lo<1||hi<lo)throw Error('Check the inclusive size window.');
    const pairs=el('mode').value==='pair',cutMode=el('ends').value==='2'?'both_end':'one_end';
    el('job').textContent='Submitting '+name+'…';
    const [df,enz,tar,pro]=await Promise.all([records(r,false),el('custom-enz').files[0]||fetchOK('/examples/common_enzymes.tsv?v=2.6.1').then(v=>v.blob()),el('custom-target').files[0]||fetchOK('/fragment-library/'+assembly+'_targets.tsv').then(v=>v.blob()),fetchOK('/downloads/library_protocol.template.yaml').then(v=>v.text())]);
    if(version!==revision)return;
    const protocol=jsyaml.load(pro);
    protocol.pipeline.run_double=pairs;protocol.fragment_selection.end_requirement.mode=cutMode;
    Object.assign(protocol.fragment_selection.length_filter,{min_length:lo,max_length:hi});
    protocol.scores.weights.final={global_cpg:weights[0],target_cpg:weights[1],roi:weights[2]};
    const form=new FormData();form.append('fragments',new Blob([bed(df)]),name+'.bed');form.append('enzymes',enz,'enzyme_input.tsv');form.append('targets',tar,'targets.tsv');form.append('protocol',new Blob([jsyaml.dump(protocol)]),'library_protocol.yaml');form.append('use_example','0');
    const j=await(await fetchOK((assembly==='mm10'?'/api/mm10':'/api')+'/run',{method:'POST',headers:{'X-cfREISD-Request':'1'},body:form})).json();
    if(!/^[a-f0-9]{20,40}$/.test(j.job_id)||!/^([a-f0-9]{64})$/.test(j.job_key))throw Error('Invalid job response.');
    const link=document.createElement('a');link.href='/bdd?assembly='+assembly+'#job='+j.job_id+'&key='+j.job_key;link.textContent='Open private V5 job for '+name;el('job').replaceChildren(link);
  }catch(e){el('job').textContent=e.message;}finally{el('v5').disabled=inputMode()!=='custom'&&!row();}
};
el('asm').value=params.get('assembly')==='mm10'?'mm10':'hg38';
if(params.get('source')!=='custom'&&(params.get('source')==='public'||params.has('sample')||location.hash==='#example'))document.querySelector('input[name="input-mode"][value="public"]').checked=true;
el('asm').onchange=()=>{
  for(const id of ['custom','custom-target','user-ref']) el(id).value='';
  el('agree').checked=false;
  groups();
};
el('group').onchange=samples;el('sample').onchange=update;
for(const id of ['mode','lo','hi','ends'])el(id).oninput=()=>{revision++;el('out').hidden=true;el('status').textContent='';};
for(const radio of document.querySelectorAll('input[name="input-mode"]'))radio.onchange=update;
for(const id of ['custom','user-ref','ref-mode'])el(id).onchange=update;

const [samplesResponse, enzymeResponse] = await Promise.allSettled([
  fetchOK('/fragment-library/curated/catalog.json').then(r => r.json()),
  fetchOK('/examples/common_enzymes.tsv?v=2.6.1').then(r => r.text())
]);
if (samplesResponse.status === 'fulfilled') catalog = samplesResponse.value;
if (enzymeResponse.status === 'fulfilled') {
  enzymes = enzymeResponse.value.trim().split(/\r?\n/).slice(1).map(line => line.split('\t')).filter(row => row[2] === 'TRUE');
}
groups(params.get('sample'));
if (!enzymes.length) el('status').textContent = 'The enzyme list could not be loaded. Reload to run a comparison.';

chartControls(el('figures'),()=>({name:'fragment-coverage',title:'Distinct covered CpGs',subtitle:runMeta.join(' · ')+' · up to 20 candidates',rows:table.slice(0,20).map(x=>[x[0],x[2]])}));

if(location.hash==='#example'&&catalog.length)el('sim').click();
