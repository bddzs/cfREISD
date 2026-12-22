import {chartControls} from '../assets/research-figure.mjs';
const el=id=>document.getElementById(id);
let result=null;
async function get(path,options){
  const response=await fetch(path,options);
  if(!response.ok){let message='Request failed ('+response.status+').';try{message=(await response.json()).error||message;}catch{}throw Error(message);}
  return response;
}
const labels={unique:'Unique locus',multiple:'Multiple loci',ambiguous:'Ambiguous sequence',unmapped:'No match'};
function show(r){
  result=r;el('results').hidden=false;
  const p=r.parameters;
  el('details').textContent=r.assembly+' · '+p.enzymes.map(x=>x.enzyme_name).join(' + ')+' · '+p.min_bp+'–'+p.max_bp+' bp · '+(p.ends==='both_end'?'both cut ends':'at least one cut end')+' · '+r.sampled+' of '+r.eligible.toLocaleString()+' eligible fragments · '+r.search_contigs+' reference sequences searched';
  const body=el('body');body.replaceChildren();
  for(const [id,label] of Object.entries(labels)){
    const row=body.insertRow();row.insertCell().textContent=label;row.insertCell().textContent=r.counts[id];
  }
  const rate=n=>n===null?'undefined (no fragments)':(100*n).toFixed(2)+'%';
  el('rates').textContent='Any-match rate '+rate(r.mapping_rate)+' · unique-match rate '+rate(r.unique_rate);
}
async function showExample(){
  el('example').disabled=true;el('results').hidden=true;el('status').textContent='';
  try {
    show(await(await get('examples/'+el('assembly').value+'.json')).json());
    el('status').textContent='Recorded whole-genome run with the displayed example settings.';
  } catch(error) { el('status').textContent=error.message; }
  finally { el('example').disabled=false; }
}
el('tsv').onclick=async()=>{
  try{
    const resp=await get('examples/'+result.assembly+'.tsv');
    const url=URL.createObjectURL(await resp.blob()),a=document.createElement('a');a.href=url;a.download=result.assembly+'_fragment_alignments.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
  }catch(e){el('status').textContent=e.message;}
};
chartControls(el('figures'),()=>({name:result.assembly+'_mappability',title:'Theoretical fragment mappability',subtitle:el('details').textContent,rows:Object.entries(labels).map(([k,label])=>[label,result.counts[k]])}));
el('example').onclick=showExample;
el('assembly').onchange=showExample;
const assembly=new URLSearchParams(location.hash.slice(1)).get('example');
if(assembly==='mm10')el('assembly').value='mm10';
await showExample();
