const $=k=>document.getElementById(k+'33');
const options=new URLSearchParams(location.search),initHash=location.hash,work=$('inputs');
const status=document.getElementById('targetStatus'),ref=()=>$('build').value;
const demo={hg38:[381727,381737,381749,381751,381754,381870],mm10:[3671000,3671003,3671031,3671038,3671041,3671073]};
const template=()=>demo[ref()].map(p=>'chr1\t'+p).join('\n')+'\n';
const notice=(s,bad=false)=>{status.textContent=s;status.classList.toggle('bad33',bad)};
const el=(kind,text)=>{const e=document.createElement(kind);e.textContent=text;return e};
let libs=[],ready=false,worker=null,last=null,blob=null;
$('build').value=options.get('assembly')==='mm10'?'mm10':'hg38';
function source(k){
 const id=$(k).value,kind=id.startsWith('full-')?'full':id,file=$(k+'file').files[0];
 return {kind,id:id.slice(5),file:['bed','cov'].includes(kind)?file:null,name:(['bed','cov'].includes(kind)?file?.name:null)||$(k).selectedOptions[0]?.textContent||''};
}
function refresh(){
 const chosen=['A','B'].map(k=>source(k).kind);
 for(const k of ['A','B']){
  const {kind}=source(k),pick=$(k+'file');
  pick.hidden=!['bed','cov'].includes(kind);
  pick.accept=kind==='bed'?'.bed,.bed.gz,.tsv,.gz,.bgz,.txt':'.cov,.cov.gz,.gz,.tsv,.txt';
  $(k+'hint').textContent=({none:k==='A'?'Choose a background in B.':'Leave empty for one sample.',bed:'Local parent fragments · BED3',full:'Full library · parent fragments spanning both bases',cov:'Local CpG calls · six columns',geo:'Full plasma coverage · 30.1 MiB · hg38',mini:'Small format control · '+ref()})[kind];
 }
 $('notice').hidden=!chosen.includes('full');
 $('depthRow').hidden=!chosen.some(k=>['cov','geo','mini'].includes(k));
 $('consent').required=!$('notice').hidden;
}
function clear(){
 $('output').hidden=true;$('body').replaceChildren();$('cards').replaceChildren();last=null;notice('');
}
function lists(inherit=false){
 const refid=ref(),catalog=libs.filter(x=>x.assembly===refid);
 const pick=inherit&&catalog.find(x=>x.sample_id===options.get('sample'));
 for(const k of ['A','B']){
  const select=$(k);select.replaceChildren();
  select.add(new Option(k==='B'?'No background':'Target list only · use B alone','none'));
  select.add(new Option('My Bismark .cov / .cov.gz','cov'));
  select.add(new Option('My parent fragments · BED3','bed'));
  select.add(new Option('Mini control · '+refid,'mini'));
  if(refid==='hg38')select.add(new Option('Plasma · GSM8645134','geo'));
  const gp=document.createElement('optgroup');gp.label='Registered libraries · fragment coverage';
  for(const x of catalog)gp.append(new Option((x.label||x.sample_id)+' · '+x.sample_id,'full-'+x.sample_id));
  if(catalog.length)select.append(gp);
  select.value=k==='B'?(pick?'full-'+pick.sample_id:'none'):(pick?'none':'cov');
  $(k+'file').value='';
 }
 $('cat').textContent=(catalog.length?catalog.length+' registered libraries available for '+refid+'. ':'Registered libraries unavailable. Local comparisons still work. ')+(pick?'Background B was preselected from Analyze. Review it before running.':inherit&&options.has('sample')?'Previous selection unavailable. Choose a background manually.':'');
 $('txt').placeholder=template().trim();$('txt').value='';$('file').value='';$('consent').checked=false;
 $('get').download=refid+'_sites.tsv';if(blob)URL.revokeObjectURL(blob);
 $('get').href=blob=URL.createObjectURL(new Blob([template()],{type:'text/tab-separated-values'}));
 $('mini').href='/validation/cfREISD_mini_'+refid+'.cov.gz';
 $('panelDL').href='/fragment-library/'+refid+'_targets.tsv';
 clear();refresh();
}
function depthValue(r,i,d){
 if(r.type==='BED')return r.counts[i]*1e6/r.rows;
 return r.counts[i]<d?null:100*r.meth[i]/r.counts[i];
}
const num=n=>String(+n.toPrecision(5));
function paint(){
 const {a,b,sites,d,firstB}=last,rs=b?[a,b]:[a];
 const pair=b&&a.type===b.type;
 const tr=el('tr','');tr.append(el('th','CpG · 1-based C'));
 for(const [j,r] of rs.entries())tr.append(el('th',(j||firstB?'B':'A')+(r.type==='BED'?' · fragments / per million':' · methylated / reads · %')));
 if(pair)tr.append(el('th',a.type==='BED'?'Difference per million':'Difference · pp'));
 $('head').replaceChildren(tr);$('body').replaceChildren();
 let shared=0,rows=0;
 for(let i=0;i<sites.length;i++){
  const row=el('tr',sites[i].join(':'));row.replaceChildren(el('td',sites[i].join(':')));
  const vals=rs.map(r=>depthValue(r,i,d));
  if($('only').checked&&rs.every(r=>!r.counts[i]))continue;
  for(const [j,r] of rs.entries()){
   const n=r.counts[i],v=vals[j];
   const t=el('td',r.type==='BED'?(n?n+' · '+num(v)+' CPM':'No fragment'):!n?'No reads':v===null?n+' reads · below cutoff':r.meth[i]+' / '+n+' · '+num(v)+'%');
   if(r.type==='COV'&&v!==null){const m=el('meter','');m.max=100;m.value=v;m.setAttribute('aria-label',num(v)+' percent');t.prepend(m)}
   row.append(t);
  }
  if(pair){
   const both=vals.every(x=>x!==null),diff=both?vals[0]-vals[1]:0;
   if(both)shared++;
   row.append(el('td',!both?'Insufficient depth':diff===0?'Equal':(diff>0?'A higher by ':'B higher by ')+num(Math.abs(diff))));
  }
  $('body').append(row);rows++;
 }
 if(!rows){const row=el('tr','');const t=el('td','No sites match this filter.');t.colSpan=4;row.append(t);$('body').append(row)}
 $('method').textContent=(pair?'CPM is fragments per million. pp is percentage points. Differences use A minus B. ':b?'Different measurement types are displayed side by side. ':'')+'Methylation uses pooled C and G counts at the selected depth threshold. Parent fragments must span the entire CG. Compare coverage at matched depths. See the guide for denominators.';
}
function show(data,depth,firstB){
 if(firstB){data.a=data.b;data.b=null}
 const {a,b,sites,dup,roi}=data;last={...data,firstB,d:depth,ref:ref()};
 $('only').checked=false;$('output').hidden=false;
 notice(ref()+' · '+sites.length+' distinct reference CpGs · '+dup+' duplicate and '+roi+' region rows skipped.');
 for(const [j,r] of [a,b].entries()){
  if(!r)continue;
  const card=el('div',''),bed=r.type==='BED';
  const hit=r.counts.filter(n=>n>=(bed?1:depth)).length;
  card.append(el('strong',(j||firstB?'B':'A')+' · '+r.name),el('p',hit+' / '+sites.length+(bed?' spanned':' with sufficient depth')+' · '+num(hit*100/sites.length)+'%'),el('small',r.rows.toLocaleString('en-US')+(bed?' parent fragments':' coverage rows')+(r.other?' · '+r.other+' noncanonical rows excluded from site matches':'')));
  if(!hit)card.append(el('p','Check the build, input type and target overlap. Unobserved sites have no methylation estimate.'));
  $('cards').append(card);
 }
 paint();
}
$('only').onchange=paint;
$('export').onclick=()=>{
 if(!last)return;
 const {sites,a,b,d,ref}=last;
 const fields=['assembly','chrom','C_1based','minimum_reads'];
 const safe=s=>String(s).replace(/[\t\n\r]/g,' ').replace(/^[=+@\s-]/,c=>"'"+c);
 for(const key of b?['A','B']:[last.firstB?'B':'A'])for(const name of ['source','kind','library_rows','sha256','reads_or_fragments','methylated','unmethylated','methylation_pct','fragments_per_million','status'])fields.push(key+'_'+name);
 fields.push('A_minus_B','difference_unit');
 const lines=[fields.join('\t')];
 sites.forEach(([c,p],i)=>{
  const row=[ref,c,p,d];
  for(const r of b?[a,b]:[a]){
   const bed=r.type==='BED',n=r.counts[i],v=depthValue(r,i,d);
   row.push(safe(r.name),r.type,r.rows,r.hash||'',n,bed?'':r.meth[i],bed?'':n-r.meth[i],bed?'':(v??'NA'),bed?v:'',bed?(n?'spanned':'no_fragment'):!n?'no_reads':v===null?'low_depth':'called');
  }
  const left=depthValue(a,i,d),right=b&&depthValue(b,i,d);
  if(b&&a.type===b.type&&left!==null&&right!==null)row.push(left-right,a.type==='BED'?'CPM':'percentage_points');else row.push('NA','');
  lines.push(row.join('\t'));
 });
 const link=el('a','');link.href=URL.createObjectURL(new Blob([lines.join('\n')+'\n'],{type:'text/tab-separated-values'}));
 link.download='cfREISD_'+ref+'_specified_CpGs.tsv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),5000);
};
function end(){worker?.terminate();worker=null;work.disabled=false;$('stop').hidden=true}
function run(){
 clear();
 const A=source('A'),B=source('B'),d=$('depthRow').hidden?1:+$('depth').value,allowed=$('consent').checked;
 if(!$('txt').value.trim())return notice('Enter your target coordinates first.',true);
 if(A.kind==='none'&&B.kind==='none')return notice('Choose at least one source.',true);
 if(!Number.isInteger(d)||d<1||d>100000)return notice('Choose an integer read depth from 1 to 100,000.',true);
 if([A,B].some(x=>['cov','bed'].includes(x.kind)&&!x.file))return notice('Choose the indicated local file, or select an available library.',true);
 if(!$('notice').hidden&&!allowed)return notice('Confirm the coordinate lookup before using a registered library.',true);
 if(B.kind!=='none'&&A.kind===B.kind&&(!A.file||A.file===B.file)&&A.id===B.id)return notice('Choose different sources for A and B.',true);
 work.disabled=true;$('stop').hidden=false;
 try{
  worker=new Worker('/validation/worker33.mjs?v=330',{type:'module'});
  worker.onmessage=({data})=>{
   if(data.status)return notice(data.status);
   end();if(data.error)notice(data.error,true);else show(data.result,d,A.kind==='none');
  };
  worker.onerror=()=>{end();notice('Unable to process files. Use an up-to-date browser and check the reference files.',true)};
  worker.postMessage({ref:ref(),text:$('txt').value,A,B,allowed});
 }catch(e){end();notice(e.message,true)}
}
function demoRun(){
 $('txt').value=template();$('file').value='';$('A').value='mini';$('B').value='none';$('depth').value=1;$('consent').checked=false;refresh();run();
}
$('run').onclick=run;$('demo').onclick=demoRun;
$('stop').onclick=()=>{end();notice('Comparison cancelled.')};
$('reset').onclick=()=>lists();
$('build').onchange=()=>lists();
work.addEventListener('input',e=>{
 clear();
 if(e.target!==$('consent'))$('consent').checked=false;
 if(e.target===$('txt'))$('file').value='';
});
for(const k of ['A','B'])$(k).onchange=()=>{$(k+'file').value='';$('consent').checked=false;refresh()};
async function loadText(file){
 clear();work.disabled=true;$('consent').checked=false;
 try{
  if(!file||file.size>2000000)throw Error('Choose a plain text file up to 2 MB.');
  $('txt').value=await file.text();notice('Review the coordinates before comparing.');
 }catch(e){$('txt').value='';notice(e.message,true)}finally{work.disabled=false}
}
$('file').onchange=()=>loadText($('file').files[0]);
$('default').onclick=async()=>{
 work.disabled=true;$('file').value='';
 try{
  const r=await fetch($('panelDL').href);if(!r.ok)throw Error();
  await loadText(await r.blob());
 }catch{notice('Reference panel unavailable.',true);work.disabled=false}
};
work.disabled=true;
const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),8000);
try{
 const [c,n]=await Promise.all(['/api/builtin-samples','/fragment-library/curated/catalog.json'].map(async path=>(await fetch(path,{signal:controller.signal})).json()));
 if(c.scope==='full')libs=c.samples.filter(v=>/^(EE|SRR)\d+$/.test(v.sample_id)&&v.fragment_count>0).map(v=>({...v,label:n.find(q=>q.sample_id===v.sample_id)?.label}));
}catch{libs=[]}finally{clearTimeout(timer)}
lists(true);work.disabled=false;
if(initHash==='#target-demo')demoRun();
if(['#example','#upload','#plasma','#hg38-test','#mm10-test'].includes(initHash))$('panel').open=false;
