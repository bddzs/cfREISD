'use strict';
const $=(s,r=document)=>r.querySelector(s), $$=(s,r=document)=>[...r.querySelectorAll(s)];
const I=(name,cls='')=>`<i data-lucide="${name}" class="${cls}"></i>`;
const esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const DEFAULT={BS:{cpg_density_enrichment:.6,cut_density:.25,size_pass_rate:.15},CES:{target_cpg_coverage:.7,target_cpg_proximity:.3},RES:{roi_base_coverage:.6,roi_cpg_coverage:.25,roi_uniformity:.15},group:{base_score:.7,efficiency_score:.3},final:{global_cpg:.3,target_cpg:.4,roi:.3}};
const FALLBACK={library_name:'cfREISD_default',enzyme_selection:{mode:'single',max_enzymes:1},fragment_selection:{end_requirement:{mode:'both_end'},length_filter:{enabled:true,min_length:100,max_length:250}},read_length:150,output:{save_subfragments:true,calculate_fragment_utilization:true},pipeline:{run_single:true,run_double:true,max_fragments:10000,sampling_mode:'uniform',random_seed:20260901,max_double_enzymes:null,max_double_pairs:null},scores:{roi_bin_size:100,proximity_tau:50,cut_density_reference:.000001,weights:structuredClone(DEFAULT)}};
const GROUP_LABELS={BS:'BS · Global CpG enrichment',CES:'CES · Target CpG coverage',RES:'RES · Region coverage',group:'Within-group weighting',final:'Final score weighting'};
const WEIGHT_LABELS={cpg_density_enrichment:'CpG density enrichment',cut_density:'Cut event density',size_pass_rate:'Size-selection pass rate',target_cpg_coverage:'Target CpG coverage',target_cpg_proximity:'Target CpG accessibility',roi_base_coverage:'ROI window coverage',roi_cpg_coverage:'CpG coverage within ROIs',roi_uniformity:'Fraction of ROI windows hit',base_score:'Base score',efficiency_score:'Efficiency score',global_cpg:'Global CpG',target_cpg:'Target CpG',roi:'Regions of interest'};
const FILES=[{key:'fragments',name:'Fragment datasets',desc:'One sample per file. Upload fragment coordinates directly.',icon:'files',ext:'BED / TSV / GZ',accept:'.bed,.tsv,.txt,.gz,.bgz',multiple:true},{key:'enzymes',name:'enzyme_input.tsv',desc:'Candidate enzymes, recognition sequences and enabled status.',icon:'scissors',ext:'TSV',accept:'.tsv,.txt'},{key:'targets',name:'targets.tsv',desc:'Target CpG sites and regions of interest, in the same reference.',icon:'scan-line',ext:'TSV',accept:'.tsv,.txt'}];
const state={files:{},errors:{},protocol:structuredClone(FALLBACK),view:'workspace',health:'checking',healthMessage:'',rows:[],coverage:null,source:'',filter:'all',search:'',job:null,jobKey:'',jobFiles:[],jobError:'',pollTimer:null,runBusy:false,runMessage:'',consent:false,example:false,cohorts:[],cohortStatus:'checking',cohortLimits:{enabled_enzymes:8,pairs:128},condition:'Gastric cancer'};
let initialProtocol=structuredClone(FALLBACK);

const COHORT_IDS={'Gastric cancer':'human_gastric_validation_v1'};
function selectedCohort(){return state.cohorts.find(c=>c.id===COHORT_IDS[state.condition])||null;}
function registeredCohortCard(){const cohort=selectedCohort();return `<section class="cohort-panel" aria-labelledby="reference-heading"><div class="section-head"><div><div class="heading-caption">REFERENCE DATA</div><h2 id="reference-heading">Choose a reference dataset</h2></div><span class="ready-badge ${state.example||cohort?'':'pending'}">${state.example?'Synthetic workflow trial':cohort?'Public-data workflow trial':'Preparation pending'}</span></div><p class="cohort-intro">Select preinstalled cfDNA data. You do not need to upload sample files.</p>${state.example?`<div class="callout neutral">${I('flask-conical')}<span><strong>Synthetic mini trial</strong><br>2 artificial samples × 500 fragments. No species, cancer or patient data is represented.</span><button class="btn" data-action="reference-mode">Back to sample input</button></div>`:`<div class="cohort-fields"><div><label class="field-label" for="species">Species</label><select id="species" class="setting-input"><option value="9606">Human (Homo sapiens)</option></select></div><div><label class="field-label" for="condition">Cancer type</label><select id="condition" class="setting-input">${Object.keys(COHORT_IDS).map(c=>`<option ${state.condition===c?'selected':''}>${c}</option>`).join('')}</select></div><div><label class="field-label" for="cohort">Reference cohort</label><select id="cohort" class="setting-input" disabled><option>${cohort?esc(cohort.label):'FinaleDB starter · not ready yet'}</option></select></div></div><div class="cohort-source"><span>${I('database')}FinaleDB · Plasma cfDNA WGS · hg38</span><a href="https://www.nature.com/articles/s41586-019-1272-6" target="_blank" rel="noreferrer">Source study ${I('external-link')}</a></div>${cohort?`<div class="callout neutral">${I('info')}<span><strong>${cohort.sample_count} samples · ${cohort.fragment_count.toLocaleString()} selected fragments</strong><br>Enzyme count: ${state.cohortLimits.enabled_enzymes===null?'no fixed cap':state.cohortLimits.enabled_enzymes+' maximum'}. Pair count: ${state.cohortLimits.pairs===null?'no fixed cap':state.cohortLimits.pairs+' maximum'}.<br>MAPQ ≥30; coordinate-prefix subset for workflow validation. Not random, genome-wide or representative of this condition.</span></div><button class="btn" data-action="cohort-inputs">${I('download')}Use two-enzyme cohort check</button>`:`<p class="cohort-status" role="status">${state.cohortStatus==='checking'?'Checking prepared datasets…':'The service has not returned a ready cohort. Refresh datasets to check again, or open the stored example.'}</p><p class="sidenote">The initial gastric cancer cohort contains two source samples. This is a workflow check, not a cancer benchmark.</p>`}`}<div class="cohort-foot"><button class="text-btn" data-action="cohorts-refresh">${I('refresh-cw')}Refresh datasets</button><a class="text-btn" href="#guide">Data sources & validation${I('arrow-up-right')}</a></div></section>`;}
// Each browser tab owns its sample selection and upload draft.
Object.assign(state, {sampleMode:'upload', assembly:'hg38', mouseHealth:'checking', panel:[], accession:'EE87893', panelError:''});
const lastSample = {hg38:'EE87893', mm10:''};
const assemblyDrafts = new Map();
let mouseCheck = 0;
function activeHealth() {
  return state.assembly === 'mm10' && !state.example ? state.mouseHealth : state.health;
}
async function checkMouseHealth() {
  const request = ++mouseCheck;
  let status = 'unavailable', reason = '';
  try {
    const response = await fetch('/api/mm10/health', {cache:'no-store',signal:AbortSignal.timeout(12000)});
    if (response.ok) { const info = await response.json(); if (info.status==='ready') status='ready'; else reason=info.message || ''; }
  } catch { /* Keep the workspace editable when a worker is offline. */ }
  if (request === mouseCheck) { state.mouseHealth = status; state.mouseMessage = reason; }
}
function assemblySamples() { return state.panel.filter(row => row.assembly === state.assembly); }
function chosenSample() { return assemblySamples().find(row => row.sample_id === state.accession); }
function selectAvailableSample() {
  const samples = assemblySamples();
  state.accession = samples.find(row => row.sample_id === lastSample[state.assembly])?.sample_id || samples[0]?.sample_id || '';
}
async function chooseAssembly(assembly) {
  if (state.runBusy || !['hg38','mm10'].includes(assembly) || state.assembly === assembly) return;
  if (chosenSample()) lastSample[state.assembly] = state.accession;
  assemblyDrafts.set(state.assembly, {
    fragments:state.files.fragments, fragmentError:state.errors.fragments, upload:state.uploadDraft,
    targets:state.files.targets, targetError:state.errors.targets, mode:state.sampleMode
  });
  const draft = assemblyDrafts.get(assembly);
  state.assembly = assembly;
  state.consent=false;
  selectAvailableSample();
  ++inputRevisions.fragments;
  ++inputRevisions.targets;
  delete state.files.fragments;
  delete state.files.targets;
  delete state.errors.fragments;
  delete state.errors.targets;
  state.uploadDraft = draft?.mode === 'upload' ? {item:draft.fragments,error:draft.fragmentError} : draft?.upload;
  if (state.sampleMode === 'upload' && state.uploadDraft) {
    if (state.uploadDraft.item) state.files.fragments = state.uploadDraft.item;
    if (state.uploadDraft.error) state.errors.fragments = state.uploadDraft.error;
  }
  if (draft?.targets && !draft.targets.isDefault) state.files.targets = draft.targets;
  if (draft?.targetError) state.errors.targets = draft.targetError;
  state.runMessage = '';
  if (assembly === 'mm10') state.mouseHealth = 'checking';
  render('assembly');
  const tasks = [];
  if (!state.files.targets && !state.errors.targets) tasks.push(loadHumanDefault('targets','targets'));
  if (assembly === 'mm10') {
    tasks.push(checkMouseHealth().then(() => {
      if (state.assembly === assembly && state.view === 'workspace') render('availability');
    }));
  }
  await Promise.all(tasks);
}
function fragmentComparisonURL() {
  const base='/fragment-library/index.html?assembly='+state.assembly;
  return state.sampleMode === 'upload' ? base+'&source=custom'
    : base+'&source=public&sample='+encodeURIComponent(chosenSample()?.sample_id || '');
}
function sampleCount() {
  if (state.example) return 2;
  if (state.sampleMode === 'upload') return state.files.fragments?.files.length || 0;
  if (state.sampleMode === 'registered') return selectedCohort()?.sample_count || 0;
  return chosenSample() ? 1 : 0;
}
function fullCatalog() {
  return typeof document !== 'undefined' && document.documentElement?.dataset?.sampleCatalog === 'full';
}
async function loadPanel() {
  try {
    const response = await fetch('/fragment-library/curated/catalog.json', {cache:'no-cache',signal:AbortSignal.timeout(15000)});
    if (!response.ok) throw Error();
    const rows = await response.json();
    if (!Array.isArray(rows) || !rows.some(row => row.sample_id === 'EE87893' && row.assembly === 'hg38')) throw Error();
    if (fullCatalog()) {
      const available = await fetch('/api/builtin-samples', {cache:'no-store',signal:AbortSignal.timeout(15000)});
      if (!available.ok) throw Error();
      const panel = await available.json();
      const metadata = new Map(rows.map(row => [row.sample_id,row]));
      if (panel.scope !== 'full' || !Array.isArray(panel.samples) || panel.samples.length !== metadata.size ||
          new Set(panel.samples.map(row => row.sample_id)).size !== metadata.size) throw Error();
      state.panel = panel.samples.map(item => {
        const meta = metadata.get(item.sample_id);
        if (!meta || meta.assembly !== item.assembly || !Number.isSafeInteger(item.fragment_count) ||
            item.fragment_count < 1 || !/^[a-f0-9]{64}$/.test(item.bed_sha256)) throw Error();
        return {...meta,...item,full:true};
      });
    } else {
      state.panel = rows;
    }
    selectAvailableSample();
    state.panelError = '';
  } catch {
    state.panel = [];
    state.panelError = fullCatalog() ? 'The verified full sample library is unavailable. Retry after installation or upload a sample.' : 'The sample list could not be loaded.';
  }
  if (state.view === 'workspace' && state.sampleMode === 'builtin' && !state.example) render('catalog');
}
async function chooseSource(mode) {
  if (state.runBusy || (mode==='registered' && state.assembly!=='hg38')) return;
  if (state.example) resetReference();
  if (mode === state.sampleMode) return;
  ++inputRevisions.fragments;
  if (state.sampleMode === 'upload') {
    state.uploadDraft = {item:state.files.fragments,error:state.errors.fragments};
  }
  delete state.files.fragments;
  delete state.errors.fragments;
  if (mode === 'upload' && state.uploadDraft) {
    if (state.uploadDraft.item) state.files.fragments = state.uploadDraft.item;
    if (state.uploadDraft.error) state.errors.fragments = state.uploadDraft.error;
  }
  state.sampleMode = mode;
  state.runMessage = '';
  state.consent = false;
  if (!state.files.targets || (state.files.targets.isDefault && state.files.targets.files[0].name !== defaultTargetName(mode))) {
    delete state.files.targets;
    render();
    await loadHumanDefault('targets');
  } else {
    render();
  }
}
function referenceCard() {
  if (state.example) return `<section class="cohort-panel" aria-labelledby="reference-heading"><h2 id="reference-heading">Synthetic mini trial</h2><p>Two synthetic samples with 500 fragments each use a 115.2 kb artificial reference. The trial contains no patient data.</p><div class="actions"><button class="btn" data-action="reference-mode">Back to sample input</button><button class="text-btn" data-action="download-examples">${I('download')}Download mini trial</button></div></section>`;
  const upload = state.sampleMode === 'upload';
  const mouse = state.assembly === 'mm10';
  const registered = state.sampleMode === 'registered';
  const sample = chosenSample();
  const modes = '<div class="sample-modes" role="group" aria-label="Sample source">' +
    '<button type="button" class="btn" data-action="sample-upload" aria-pressed="'+upload+'">'+I('upload')+'Upload my samples</button>' +
    '<button type="button" class="btn" data-action="sample-builtin" aria-pressed="'+(!upload&&!registered)+'">'+I('database')+'Built-in samples</button></div>';
  if (registered) return modes + registeredCohortCard();
  const species = '<div><label class="field-label" for="sample-species">Species and assembly</label><select id="sample-species" class="setting-input" '+(state.runBusy?'disabled':'')+'><option value="hg38" '+(!mouse?'selected':'')+'>Human · hg38</option><option value="mm10" '+(mouse?'selected':'')+'>Mouse · mm10</option></select></div>';
  const samples = assemblySamples();
  const options = samples.map(row => '<option value="'+esc(row.sample_id)+'" '+(row.sample_id===state.accession?'selected':'')+'>'+esc(row.label)+' · '+esc(row.sample_id)+'</option>').join('');
  const data = upload
    ? species + ('<div class="sample-upload" data-drop="fragments"><div class="uploadline336"><button type="button" class="btn" data-edit="files" aria-describedby="bed336">'+I('upload')+(state.files.fragments?'Replace files':'Choose files')+'</button><input hidden type="file" id="file-fragments" data-file="fragments" aria-label="Your fragment files" multiple accept=".bed,.tsv,.txt,.bgz,.gz">'+
      (state.files.fragments ? '<div class="names336"><span translate="no">'+state.files.fragments.files.map(f=>esc(f.name)).join(' · ')+'</span><button class="text-btn" data-remove="fragments">Remove files</button></div>':'<span>or drop fragment files here</span>')+
      '</div><p id="bed336">One BED3 file per sample. Separate chromosome, start and end with tabs. Coordinates are zero-based with the end excluded. Gzip accepted.</p><p>Up to 16 samples · 20 MiB per file · 30 MiB total</p>'+
      (state.errors.fragments?'<p class="file-error" role="alert">'+esc(state.errors.fragments)+'</p>':'')+'</div>')
    : '<div class="cohort-fields">'+species+'<div><label class="field-label" for="panel-sample">Cancer type or model · sample</label><select id="panel-sample" class="setting-input" '+(samples.length&&!state.runBusy?'':'disabled')+'>'+(options||'<option>'+(state.panelError?'No samples available':'Loading samples…')+'</option>')+'</select></div></div>'+
      '<div id="sample-description">'+(sample ? '<div class="selection334">'+esc(sample.label)+' · '+esc(sample.sample_id)+'</div><p class="cohort-source">'+esc(sample.source)+(sample.full?' · Full source library · ':' · Workflow subset · ')+(Number.isInteger(sample.fragment_count)?sample.fragment_count.toLocaleString('en-US')+' parent fragments · ':'')+(mouse?'mm10, mouse host of a xenograft.':'hg38, human plasma cfDNA.')+'</p>'+(sample.full?'':'<a class="text-btn" href="/fragment-library/curated/'+esc(sample.sample_id)+'.bed.gz" download>'+I('download')+'Download sample BED3</a>')
        : state.panelError ? '<p role="alert">'+esc(state.panelError)+' <button class="text-btn" data-action="sample-retry">Retry</button></p>' : '')+'</div>';
  return '<section class="cohort-panel" aria-labelledby="reference-heading"><h2 id="reference-heading">Sample input</h2>'+modes+data+
    '<details class="resources334"><summary>Sample sources and checks</summary><div class="cohort-foot"><a class="text-btn" href="/fragment-library/compatibility.html">Sample compatibility &amp; sources</a>'+(fullCatalog()?'':'<a class="text-btn" href="/downloads/cfREISD_cloud_samples_21.zip" download>Download all 21 sample subsets</a>')+'<a class="text-btn" href="'+esc(fragmentComparisonURL())+'">'+(fullCatalog()?'Browser preview (example subset)':'Browser fragment comparison')+'</a><button class="text-btn" data-action="sample-registered" '+(mouse?'disabled title="Human hg38 cohort"':'')+'>Two-sample gastric workflow check</button></div></details></section>';
}
async function cohortHealth(){try{const r=await fetch('/api/cohorts',{cache:'no-store',credentials:'omit',signal:AbortSignal.timeout(15000)});if(!r.ok)throw Error();const d=await r.json();state.cohorts=Array.isArray(d.cohorts)?d.cohorts.filter(c=>Object.values(COHORT_IDS).includes(c.id)&&c.tax_id===9606&&c.assembly==='hg38'&&c.validation_scope==='workflow_only'):[];state.cohortStatus=d.status||'checked';state.cohortLimits={enabled_enzymes:d.limits?.enabled_enzymes===null?null:Number.isInteger(d.limits?.enabled_enzymes)&&d.limits.enabled_enzymes>0?d.limits.enabled_enzymes:8,pairs:d.limits?.pairs===null?null:Number.isInteger(d.limits?.pairs)&&d.limits.pairs>0?d.limits.pairs:128};}catch{state.cohorts=[];state.cohortStatus='unavailable';}if(state.view==='workspace' && state.sampleMode==='registered')render();}
// Catalog order matters when a user sets an explicit cap on pairs.
// Checked against NEB, Alphabetized List of Recognition Sequences, 2026-12-22.
// Forward strand only. The screen does not model methylation sensitivity.
const catalog336 = [["MspI", "C^CGG"],
  ["HhaI", "GCG^C"],
  ["HpyCH4IV", "A^CGT"],
  ["TaqI", "T^CGA"],
  ["AluI", "AG^CT"],
  ["HaeIII", "GG^CC"],
  ["MseI", "T^TAA"],
  ["RsaI", "GT^AC"],
  ["EcoRI", "G^AATTC"],
  ["HindIII", "A^AGCTT"],
  ["BamHI", "G^GATCC"],
  ["PstI", "CTGCA^G"],
  ["EcoRV", "GAT^ATC"],
  ["KpnI", "GGTAC^C"],
  ["XbaI", "T^CTAGA"],
  ["XhoI", "C^TCGAG"],
  ["BfaI", "C^TAG"],
  ["HpyCH4V", "TG^CA"],
  ["MluCI", "^AATT"],
  ["BstUI", "CG^CG"],
  ["NlaIII", "CATG^"],
  ["DpnII", "^GATC"],
  ["HpaII", "C^CGG"],
  ["SacI", "GAGCT^C"],
  ["SacII", "CCGC^GG"],
  ["SmaI", "CCC^GGG"],
  ["NotI", "GC^GGCCGC"],
  ["SalI", "G^TCGAC"],
  ["SpeI", "A^CTAGT"],
  ["NdeI", "CA^TATG"],
  ["NcoI", "C^CATGG"],
  ["NheI", "G^CTAGC"],
  ["ApaI", "GGGCC^C"],
  ["BglII", "A^GATCT"],
  ["PvuII", "CAG^CTG"],
  ["SphI", "GCATG^C"],
  ["XmaI", "C^CCGGG"],
  ["HpaI", "GTT^AAC"],
  ["MluI", "A^CGCGT"],
  ["AgeI", "A^CCGGT"]];
const standard336 = catalog336.slice(0,19);
const byName336 = new Map(catalog336.map(([n,m])=>[n.toLowerCase(),m]));
const yes336 = r=>/^(true|1|yes|y)$/i.test(r.enabled??'TRUE');
const row336 = ([enzyme_name,recognition_sequence],active=true)=>({enzyme_name,recognition_sequence,enabled:active?'TRUE':'FALSE'});
const id336 = r=>r.enzyme_name.toLowerCase();
function options336(){
  const rows=state.files.enzymes?.parsed.rows||[];
  const imported=new Map(rows.map(r=>[id336(r),r]));
  const options=rows.filter(r=>!byName336.has(id336(r)));
  for(const pair of catalog336) options.push(imported.get(pair[0].toLowerCase())||row336(pair,false));
  return options;
}
function motif336(seq){
  return esc(seq).replace('^','<b>^</b>');
}
function menu336(){
  const current=state.files.enzymes, rows=options336();
  const count=enabledEnzymeNames().length;
  return `<section id="enzyme336" class="file-card" data-drop="enzymes" aria-labelledby="heading336">
    <div class="head336"><div class="title336"><span class="file-icon">${I('scissors')}</span><h3 id="heading336">Restriction enzymes</h3></div>
    <div class="buttons336">
    <button type="button" class="btn select336" data-edit="choose" aria-expanded="false" aria-controls="choices336"><span id="count336" aria-live="polite">${count} selected</span>${I('chevron-down')}</button>
    <button type="button" class="btn" data-edit="add" aria-controls="manual336" aria-expanded="false">${I('plus')}Add enzyme</button></div></div>
    <div id="choices336" class="sub336" hidden>
      <div class="filters336">
        <input id="find336" autocomplete="off" spellcheck="false" placeholder="Search by name or sequence" aria-label="Search by enzyme name or recognition sequence">
        <label><input type="checkbox" id="selected336"> Selected only</label>
      </div>
      <div class="tools336">
        <button type="button" data-edit="all">Select all ${rows.length}</button><button type="button" data-edit="none">Clear all</button><button type="button" data-edit="defaults">Default 19</button>
        <span id="match336" role="status"></span>
      </div>
      <div class="list336" role="group" aria-label="Enzymes and cut sites" translate="no">${rows.map((r,i)=>`<div class="option336" data-opt="${i}"><label><input type="checkbox" data-pick="${i}" ${yes336(r)?'checked':''}><span>${esc(r.enzyme_name)}</span><code>${motif336(r.recognition_sequence)}</code></label>${byName336.has(id336(r))?'':`<button type="button" data-edit="delete" data-del="${i}" aria-label="Remove ${esc(r.enzyme_name)}" title="Remove this entry">×</button>`}</div>`).join('')}</div>
      <div class="bottom336"><span><b>^</b> marks the 5′ strand cut. <a href="/guide.html#enzyme-catalog" target="_blank" rel="noopener">Catalog &amp; limits ↗</a></span><button class="btn" type="button" data-edit="done">Done</button></div>
    </div>
    <form id="manual336" class="sub336" hidden novalidate autocomplete="off">
      <div class="bottom336"><strong>Custom enzyme</strong><button type="button" data-edit="template">Use DraI template</button></div>
      <div class="fields336">
        <label>Name<input id="name336" autocapitalize="none" maxlength="64" spellcheck="false" placeholder="DraI" required></label>
        <label>Recognition site (5′ → 3′)<input id="seq336" autocapitalize="characters" spellcheck="false" maxlength="64" placeholder="TTTAAA" required></label>
        <label>Cut after (bases)<input id="cut336" inputmode="numeric" maxlength="3" placeholder="3" required></label>
      </div>
      <p>Enter the site and cut offset, or paste a site with one caret. For example, <code translate="no">TTT^AAA</code> cuts after base 3. Use 0 for a cut before the first base. For cuts outside the site, import a TSV.</p>
      <div class="bottom336"><output id="preview336" translate="no" aria-live="polite"></output><div class="buttons336"><button type="button" data-edit="cancel">Cancel</button><button type="submit" class="btn primary">Add &amp; select</button></div></div>
      <p id="error336" role="alert" hidden></p>
    </form>
    <div class="foot336"><span id="source336">${current?.isDefault?'40 built-in enzymes':current?.edited?'Custom selection':current?esc(current.files[0].name):'Choose enzymes above'}</span>
    <div class="tools336"><button type="button" data-edit="import">Import TSV</button><button type="button" data-edit="export" ${count?'':'disabled'}>Download TSV</button>
    <input type="file" id="file-enzymes" data-file="enzymes" aria-label="Import enzyme TSV" accept=".tsv,.txt" hidden></div></div>
    <p id="note336" role="status" hidden></p><p id="issue336" role="alert" ${state.errors.enzymes?'':'hidden'}>${esc(state.errors.enzymes||'')}</p>
  </section>`;
}
function setRows336(rows,reset=false){
  const old=state.files.enzymes;
  const header=reset||!old?['enzyme_name','recognition_sequence','enabled']:[...old.parsed.header];
  if(!header.includes('enabled'))header.push('enabled');
  const output=rows.map(r=>({...r,enabled:yes336(r)?'TRUE':'FALSE'}));
  // Keep disabled entries in the editor. Send only checked entries, in stable table order.
  const body=[header.join('\t'),...output.filter(yes336).map(r=>header.map(k=>Object.hasOwn(r,k)?r[k]:'').join('\t'))].join('\n')+'\n';
  const f=new File([body],'enzyme_input.tsv',{type:'text/tab-separated-values'});
  const item={files:[f],parsed:{header,rows:output},edited:true};
  if(f.size>20*1024*1024)throw Error('The enzyme TSV is larger than 20 MiB.');
  checkUploadSize({...state.files,enzymes:item});
  ++inputRevisions.enzymes;
  state.files.enzymes=item;
  delete state.errors.enzymes;
  state.runMessage='';state.consent=false;
}
function issue336(){
  if (state.example) return '';
  if (state.errors.enzymes) return 'Review the enzyme file or reselect enzymes.';
  if (pending336) return 'Wait for the enzyme file to finish loading.';
  if(!value('pipeline.run_single',true)&&!value('pipeline.run_double',true)) return 'Select at least one screening mode.';
  if (!enabledEnzymeNames().length) return 'Select at least one enzyme.';
  if (!value('pipeline.run_single',true)&&value('pipeline.run_double',true)&&!summary().pairs)
    return 'Pairs need at least two enabled enzymes. Check your selection and pair limits.';
  return '';
}
let pending336=false;
function note336(){
  const note=$('#note336');
  if(!note)return;
  const active=(state.files.enzymes?.parsed.rows||[]).filter(yes336);
  const motifs=active.map(x=>x.recognition_sequence.toUpperCase());
  const notes=[];
  const problem=issue336();
  if(problem)notes.push(problem);
  if(new Set(motifs).size<motifs.length) notes.push('Some enzymes share a cut site. V5 does not model methylation sensitivity.');
  if(value('pipeline.run_double',true)&&summary().pairs>171)notes.push('More pairs can take longer. Check the pair count before running.');
  note.textContent=notes.join(' ');note.hidden=!notes.length;
}
function filter336(){
  const q=$('#find336').value.trim().toLowerCase(),only=$('#selected336').checked;
  const rows=options336();
  let n=0;
  $$('#choices336 [data-opt]').forEach(el=>{
    const r=rows[+el.dataset.opt];
    const seq=r.recognition_sequence.toLowerCase();
    el.hidden=!!((only&&!yes336(r)) || ![id336(r),seq,seq.replace('^','')].some(s=>s.includes(q)));
    if(!el.hidden)n++;
  });
  $('#match336').textContent=n?`${n} shown`:'No matches';
}
function toggle336(what){
  for(const [key,id] of [['choose','#choices336'],['add','#manual336']]){
    $(id).hidden=key!==what;
    $('[data-edit="'+key+'"]').setAttribute('aria-expanded',String(key===what));
  }
  if(what==='choose'){filter336();$('#find336').focus({preventScroll:true})}
  if(what==='add')$('#name336').focus({preventScroll:true});
}
function sync336(rebuild=false){
  if(rebuild){
    const box=$('#enzyme336');
    const t=document.createElement('template');t.innerHTML=menu336();
    box.replaceWith(t.content);
  }
  const rows=options336();
  const n=enabledEnzymeNames().length;
  $('#count336').textContent=n+' selected';
  $('#source336').textContent='Custom selection';
  $('#issue336').hidden=true;
  $('[data-edit="export"]').disabled=!n;
  $('#data-consent').checked=false;
  $('#run-message').textContent='';
  $$('#enzyme336 [data-pick]').forEach(el=>{el.checked=yes336(rows[+el.dataset.pick])});
  filter336();render('selection');note336();
}
function change336(action,index){
  const opts=options336();
  const curr=state.files.enzymes?.parsed.rows||[];
  const active=opts.map((r,i)=>({...r,enabled:(
    action==='all'||(action==='defaults'&&standard336.some(([n])=>n.toLowerCase()===id336(r)))||
    (action==='toggle'&&(i===index?!yes336(r):yes336(r)))||(action==='delete'&&yes336(r)))?'TRUE':'FALSE'}));
  const known=new Set(curr.map(id336));
  if(active.some(r=>yes336(r)&&!/[\^(]/.test(r.recognition_sequence)))throw Error('Add a cut position before enabling this entry.');
  const map=new Map(active.map(r=>[id336(r),r]));
  const sorted=(action==='defaults'?[...standard336.map(([n])=>map.get(n.toLowerCase())),...active.filter(r=>!standard336.some(([n])=>n.toLowerCase()===id336(r)))]:[...curr.map(r=>map.get(id336(r))),...active.filter(r=>!known.has(id336(r)))]);
  setRows336(sorted.filter(r=>action!=='delete'||id336(r)!==id336(opts[index])));
  sync336(action==='delete');
  if(action==='delete')toggle336('choose');
}
function newMotif336(){
  const raw=$('#seq336').value.trim().toUpperCase();
  if(!/^[ACGTRYSWKMBDHVN]+$/.test(raw))throw Error('Enter only IUPAC DNA letters and one cut offset.');
  const pos=$('#cut336').value.trim();
  if(!/^\d+$/.test(pos)||Number(pos)>raw.length)throw Error('Use an integer from 0 to '+raw.length+' for this site.');
  return raw.slice(0,+pos)+'^'+raw.slice(+pos);
}
function preview336(){
  const field=$('#seq336');
  const seq=field.value.trim().toUpperCase();
  if(/^[ACGTRYSWKMBDHVN]*\^[ACGTRYSWKMBDHVN]*$/.test(seq)){
    $('#cut336').value=String(seq.indexOf('^'));
    field.value=seq.replace('^','');
  }
  $('#error336').hidden=true;
  try{$('#preview336').textContent=newMotif336()}catch{$('#preview336').textContent=''}
}
function add336(){
  const name=$('#name336').value.trim(),key=name.toLowerCase();
  if(!/^[a-zA-Z][a-zA-Z0-9_.-]{0,63}$/.test(name))throw Error('Start with a letter. Use letters, digits, dots, dashes or underscores.');
  if(options336().some(r=>id336(r)===key))throw Error('This name already exists. Select the enzyme from the list.');
  const motif=newMotif336();
  if(key==='drai'&&motif!=='TTT^AAA')throw Error('The DraI template uses TTT^AAA. Check the site and cut.');
  const curr=state.files.enzymes?.parsed.rows||[];
  setRows336([...curr,row336([name,motif])]);
  sync336(true);
  toggle336('choose');
  const newBox=$('#choices336 [data-pick="'+options336().findIndex(r=>id336(r)===key)+'"]');
  newBox?.focus({preventScroll:true});newBox?.scrollIntoView({block:'nearest'});
  toast(name+' added and selected.');
}
document.addEventListener('submit',e=>{
  if(e.target.id!=='manual336')return;
  e.preventDefault();
  if(state.runBusy||pending336)return;
  try{add336()}catch(err){const box=$('#error336');box.textContent=err.message;box.hidden=false}
});
document.addEventListener('click',e=>{
  const b=e.target.closest('[data-edit]');
  if(!b||state.runBusy||pending336)return;
  const key=b.dataset.edit;
  if(key==='files'){$('#file-fragments').click();return}
  if(key==='add'||key==='choose'){toggle336(b.getAttribute('aria-expanded')==='true'?'':key);return}
  if(key==='done'||key==='cancel'){
    if(key==='cancel'){$('#manual336').reset();preview336()}
    toggle336('');$('[data-edit="'+(key==='cancel'?'add':'choose')+'"]').focus({preventScroll:true});return;
  }
  if(key==='template'){$('#name336').value='DraI';$('#seq336').value='TTTAAA';$('#cut336').value='3';preview336();return}
  if(key==='import'){$('#file-enzymes').click();return}
  if(key==='export'){const f=state.files.enzymes?.files?.[0];if(f)download('enzyme_input.tsv',f,'text/tab-separated-values');return}
  try{change336(key,+b.dataset.del)}catch(err){toast(err.message);render()}
});
document.addEventListener('input',e=>{
  if(e.target.id==='find336')filter336();
  if(e.target.closest('#manual336'))preview336();
});
document.addEventListener('change',e=>{
  const c=e.target;
  if(c.id==='selected336')filter336();
  if(c.hasAttribute('data-pick')){
    if(state.runBusy||pending336){c.checked=!c.checked;return}
    try{change336('toggle',+c.dataset.pick)}catch(err){toast(err.message);render()}
  }
});
document.addEventListener('keydown',e=>{
  if(e.key==='Escape'&&e.target.closest('#enzyme336')){
    const source=$('#manual336').hidden?'choose':'add';toggle336('');$('[data-edit="'+source+'"]').focus();
  }
});

const inputRevisions = {enzymes:0, targets:0, fragments:0};
const humanDefaultFiles = {enzymes:'common_enzymes.tsv', targets:'hg38_cpg_island_targets.tsv'};
let publicInputDraft = null;

function defaultTargetName(mode) {
  if (mode !== 'registered' && state.assembly === 'mm10') return 'mm10_targets.tsv';
  if (mode === 'builtin') return fullCatalog() ? 'hg38_targets.tsv' : 'hg38_example_targets.tsv';
  if (mode === 'upload') return 'hg38_targets.tsv';
  return humanDefaultFiles.targets;
}

function exampleURL(name) {
  return '/examples/' + name + (name === 'common_enzymes.tsv' ? '?v=2.6.1' : '');
}
function defaultLink(key, synthetic=false) {
  const names = synthetic ? {enzymes:'enzyme_input.tsv',targets:'targets.tsv'} : humanDefaultFiles;
  const name = names[key];
  if (key==='targets' && !synthetic && state.sampleMode!=='registered') {
    const file = defaultTargetName(state.sampleMode);
    const label = state.assembly==='mm10' ? 'Download mm10 targets' : file==='hg38_example_targets.tsv' ? 'Download shared example targets' : 'Download hg38 targets';
    return '<a class="text-btn" href="/fragment-library/'+file+'" download="'+file+'">'+I('download')+label+' (TSV)</a>';
  }
  const labels = synthetic ? {enzymes:'Download mini trial enzymes',targets:'Download synthetic targets'}
                          : {enzymes:'Download default enzymes',targets:'Download hg38 targets'};
  const label = labels[key];
  return `<a class="text-btn" href="${exampleURL(name)}" download="${name}">${I('download')}${label} (TSV)</a>`;
}

async function inputFromURL(key, url, name) {
  const response = await fetch(url, {signal:AbortSignal.timeout(15000)});
  if (!response.ok) throw Error('Could not load '+name+'.');
  const file = new File([await response.blob()], name, {type:'text/tab-separated-values'});
  return readInput(key, [file]);
}

async function loadHumanDefault(key, update) {
  if (state.example) return;
  const name = humanDefaultFiles[key];
  const revision = ++inputRevisions[key];
  try {
    const panelTargets = key === 'targets' && state.sampleMode !== 'registered';
    const filename = panelTargets ? defaultTargetName(state.sampleMode) : name;
    const item = await inputFromURL(key, panelTargets ? '/fragment-library/'+filename : exampleURL(name), filename);
    if(key==='enzymes' && (item.parsed.rows.length!==19 || !item.parsed.rows.every((r,i)=>r.enzyme_name===standard336[i][0]&&r.recognition_sequence===standard336[i][1]&&yes336(r))))throw Error('Unexpected default catalog.');
    if (revision!==inputRevisions[key] || state.example) return;
    checkUploadSize({...state.files,[key]:item});
    state.files[key] = {...item,isDefault:true};
    delete state.errors[key];
  } catch (error) {
    if (revision!==inputRevisions[key] || state.example) return;
    state.errors[key] = 'Default file could not be loaded. Use the default button to retry or upload your file.';
  }
  if (state.view==='workspace') render(update);
}

function fillHumanDefaults() {
  return Promise.all(Object.keys(humanDefaultFiles).filter(key=>!state.files[key]&&!state.errors[key]).map(key => loadHumanDefault(key, key)));
}

function reserveInputGroup() {
  pending336=false;
  const keys = Object.keys(inputRevisions);
  const revisions = keys.map(key=>++inputRevisions[key]);
  return () => keys.every((key,i)=>inputRevisions[key]===revisions[i]);
}

async function cohortInputs() {
  const c = selectedCohort();
  if (!c) {toast('Prepare and validate this cohort first.');return;}
  const current = reserveInputGroup();
  try {
    const [enzymes,targets] = await Promise.all([
      inputFromURL('enzymes','/examples/enzyme_input.tsv','enzyme_input.tsv'),
      inputFromURL('targets','/api/cohorts/'+c.id+'/targets','validation_targets.tsv')
    ]);
    if (!current()) return;
    const inputs = {enzymes,targets};
    checkUploadSize(inputs);
    state.files=inputs;state.errors={};
    state.runMessage='These cohort-specific reference CpGs and ROIs were selected for a workflow check.';
    render();
  } catch (error) {if(current()) toast(error.message);}
}
function resetReference() {
  reserveInputGroup();
  state.files = publicInputDraft?.files || {};
  state.errors = publicInputDraft?.errors || {};
  if(publicInputDraft?.protocol)state.protocol=publicInputDraft.protocol;
  publicInputDraft=null;
  state.example=false;state.consent=false;state.runMessage='';
  render();
  return fillHumanDefaults();
}

function icons(){if(window.lucide)lucide.createIcons();}
function toast(t){const el=$('#toast');el.textContent=t;el.classList.add('visible');clearTimeout(toast.timer);toast.timer=setTimeout(()=>el.classList.remove('visible'),4200);}
function download(name,data,type='text/plain;charset=utf-8'){const u=URL.createObjectURL(new Blob([data],{type}));const a=document.createElement('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1500);}
function parseTSV(text){const lines=text.replace(/^\uFEFF/,'').split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith('#'));if(!lines.length)throw Error('The file is empty.');const header=lines[0].split('\t').map(s=>s.trim());if(header.length<2)throw Error('Use a tab-separated file with a header row.');if(new Set(header).size!==header.length)throw Error('Column names must be unique.');return{header,rows:lines.slice(1).map((line,i)=>{const vals=line.split('\t');if(vals.length!==header.length)throw Error(`Row ${i+2} has a different number of columns.`);return Object.fromEntries(header.map((k,j)=>[k,vals[j].trim()]));})};}
function value(path,fallback){let v=state.protocol;for(const k of path.split('.')){if(v===null||typeof v!=='object'||!Object.hasOwn(v,k))return fallback;v=v[k];}return v;}
function setValue(path,next){let obj=state.protocol;const keys=path.split('.');for(const k of keys.slice(0,-1)){if(!obj[k]||typeof obj[k]!=='object')obj[k]={};obj=obj[k];}obj[keys.at(-1)]=next;}
function weights(){return state.protocol.scores.weights;}
function protocolErrors(){const errors=[];for(const[g,vals]of Object.entries(weights())){const v=Object.values(vals);if(v.some(x=>typeof x!=='number'||!Number.isFinite(x)||x<0||x>1))errors.push(`${g}: weights must be numbers between 0 and 1.`);else if(Math.abs(v.reduce((a,b)=>a+b,0)-1)>1e-6)errors.push(`${g}: weights must sum to 1.`);}const min=value('fragment_selection.length_filter.min_length',100),max=value('fragment_selection.length_filter.max_length',250);if(!Number.isInteger(min)||!Number.isInteger(max)||min<1||max<min)errors.push('Enter a valid fragment length range.');for(const p of ['read_length','scores.roi_bin_size','scores.proximity_tau']){const v=value(p,null);if(!Number.isInteger(v)||v<1)errors.push(`${p} must be a positive integer.`);}for(const p of ['pipeline.max_fragments','pipeline.max_double_enzymes','pipeline.max_double_pairs']){const v=value(p,null);if(v!==null&&(!Number.isInteger(v)||v<1))errors.push(`${p} must be a positive integer or left blank.`);}const cut=value('scores.cut_density_reference',.000001);if(typeof cut!=='number'||!Number.isFinite(cut)||cut<=0)errors.push('Cut-density reference must be positive.');const seed=value('pipeline.random_seed',20260901);if(!Number.isInteger(seed)||seed<0)errors.push('Random seed must be a non-negative integer.');for(const path of ['pipeline.run_single','pipeline.run_double','fragment_selection.length_filter.enabled','output.save_subfragments','output.calculate_fragment_utilization'])if(typeof value(path,true)!=='boolean')errors.push(path+' must be true or false.');if(value('pipeline.max_fragments',null)>1000000)errors.push('Choose 1–1,000,000 per sample or leave blank for all.');if(!['uniform','head','reservoir'].includes(value('pipeline.sampling_mode','reservoir')))errors.push('Select a supported sampling strategy.');if(!value('pipeline.run_single',true)&&!value('pipeline.run_double',true))errors.push('Select at least one screening mode.');return errors;}
function mergeProtocol(defaults,input,path='protocol'){if(!input||typeof input!=='object'||Array.isArray(input))throw Error(path+' must be a mapping.');const out={...input};for(const[k,d]of Object.entries(defaults)){if(!Object.hasOwn(input,k))out[k]=structuredClone(d);else if(d&&typeof d==='object'&&!Array.isArray(d))out[k]=mergeProtocol(d,input[k],path+'.'+k);}return out;}
function serializeProtocol(){return jsyaml.dump(state.protocol,{lineWidth:120,noRefs:true});}
function enabledEnzymeNames() {
  return (state.files.enzymes?.parsed.rows || [])
    .filter(row => /^(true|1|yes|y)$/i.test(row.enabled ?? 'TRUE'))
    .map(row => row.enzyme_name);
}
function summary(){const samples=sampleCount(),n=enabledEnzymeNames().length;const maxE=value('pipeline.max_double_enzymes',null),maxP=value('pipeline.max_double_pairs',null),count=maxE===null?n:Math.min(n,maxE);let pairs=count*(count-1)/2;if(maxP!==null)pairs=Math.min(pairs,maxP);return{samples,enzymes:n,pairs};}
function nav(){for(const link of $$('#compare33,#jump33'))link.href=coord33();const names={workspace:'Analyze',results:'Results',weights:'Analysis parameters',guide:'Help & tutorial',about:'Methods & contact',privacy:'Privacy & license'};$$('[data-view]').forEach(a=>{const current=a.dataset.view===state.view;a.classList.toggle('active',current);if(current)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current')});$('#crumb-title').textContent=names[state.view];$('#result-count').textContent=state.rows.length;$('#result-count').hidden=!state.rows.length;$('#engine-label').textContent=activeHealth()==='ready'?'Service ready':activeHealth()==='checking'?'Checking availability…':state.assembly==='hg38' && state.healthMessage?.startsWith('Live analysis is not configured.')?'Live service not configured':'Service temporarily unavailable';$('#engine-dot').classList.toggle('connected',activeHealth()==='ready');}
function heading(caption,title,subtitle,action=''){return`<div class="page-heading"><div><div class="heading-caption">${caption}</div><h1>${title}</h1><p>${subtitle}</p></div>${action}</div>`;}
function availabilityHint() {
  const status = activeHealth();
  if (status === 'ready') return '';
  if (status === 'checking') return 'Checking V5 availability…';
  return (state.assembly==='mm10' && !state.example && state.mouseMessage ? esc(state.mouseMessage) : (state.example?'V5':state.assembly+' V5')+' is unavailable on this host.')+' <button class="text-btn" data-action="health">Check again</button>';
}
function fileCard(f){const item=state.files[f.key];return`<article class="file-card ${item?'has-file':''}" data-drop="${f.key}"><div class="file-card-head"><span class="file-icon">${I(f.icon)}</span><span class="file-ext">${f.ext}</span></div><h3>${f.name}</h3><p>${f.desc}</p>${item?`<button class="icon-btn file-remove" data-remove="${f.key}" aria-label="Remove ${f.name}">${I('x')}</button><span class="file-name">${I('check-check')} ${f.key==='fragments'?`${item.files.length} sample file${item.files.length>1?'s':''}`:esc(item.files[0].name)}</span>`:''}${item?.isDefault?`<p class="enzyme-count-note">${f.key==='enzymes'?'Default • common restriction enzymes':(item.files[0].name==='hg38_example_targets.tsv'?'Workflow example • ':state.assembly+' default • ')+item.parsed.rows.length.toLocaleString()+' target rows'}</p>`:''}${f.key==='enzymes'&&item?.parsed?`<p class="enzyme-count-note">${item.parsed.rows.length} rows · ${item.parsed.rows.filter(r=>/^(true|1|yes|y)$/i.test(r.enabled??'TRUE')).length} enabled</p>`:''}<div class="file-upload-area"><label class="btn" role="button" tabindex="0" for="file-${f.key}">${I(item?'refresh-cw':'upload')}${item?'Replace':'Choose file'+(f.multiple?'s':'')}</label><input type="file" id="file-${f.key}" data-file="${f.key}" accept="${f.accept}" ${f.multiple?'multiple':''} hidden><small>${item?`${(item.files.reduce((a,b)=>a+b.size,0)/1024).toFixed(1)} KB`:'or drag & drop'}</small></div><div class="default-file-links">${defaultLink(f.key)}${!item?.isDefault?`<button class="text-btn" data-action="default-${f.key}">${I('rotate-ccw')}Use default</button>`:''}</div>${state.errors[f.key]?`<div class="file-error" role="alert">${esc(state.errors[f.key])}</div>`:''}</article>`;}
function fragmentEndSelect() {
  const mode = value('fragment_selection.end_requirement.mode', 'both_end');
  const both = ['both_end', 'both_enzyme'].includes(mode);
  const one = ['one_end', 'at_least_one_enzyme'].includes(mode);
  return `<label class="field-label" for="end-mode">Restriction cuts required at</label>
    <select id="end-mode" data-select="fragment_selection.end_requirement.mode">
      ${both || one ? '' : `<option selected disabled>Protocol setting: ${esc(mode)}</option>`}
      <option value="both_end" ${both ? 'selected' : ''}>Both ends</option>
      <option value="one_end" ${one ? 'selected' : ''}>At least one end</option>
    </select>`;
}
// V32 — each cap is per sample, applied before both screens.
const tabJobs = new Map();
function keepJob() {
  if(!state.job?.job_id || !state.jobKey) return;
  const id=state.job.job_id;
  if(!tabJobs.has(id)) tabJobs.set(id,{hash:jobHash(),assembly:state.jobAssembly});
  if(tabJobs.size>12) tabJobs.delete(tabJobs.keys().next().value);
}
function recentJobs(){
  if(!tabJobs.size) return '';
  return '<div class="tab-jobs"><span>Jobs in this tab</span>'+[...tabJobs].reverse().map(([id,r])=>
    '<button type="button" data-tabjob="'+esc(id)+'" '+(state.job?.job_id===id?'aria-current="true" disabled':'')+'>'+esc(r.assembly)+' · '+esc(id.slice(0,8))+'</button>').join('')+
    '<a class="text-btn" href="#workspace">+ New analysis</a></div>';
}
function capSelector(){
  const cap=value('pipeline.max_fragments',null);
  const mode=value('pipeline.sampling_mode','uniform');
  const presets=[[10000,'Quick · 10,000'],[50000,'Standard · 50,000'],[200000,'Extended · 200,000'],[null,'All fragments']];
  const custom=!presets.some(([n])=>n===cap);
  const strategy=mode==='head'?'First rows only · coordinate bias':mode==='reservoir'?'Seeded reservoir sample':'Seeded random sample';
  return '<div class="cap-choice"><label class="field-label" for="cap32">Parent fragments per sample</label>'+
    '<select id="cap32" '+(state.runBusy?'disabled':'')+'>'+presets.map(([n,t])=>'<option value="'+(n??'all')+'" '+(cap===n?'selected':'')+'>'+t+'</option>').join('')+
    '<option value="custom" '+(custom?'selected':'')+'>'+(custom?'Custom · '+esc(cap):'Custom amount…')+'</option></select>'+
    '<div class="scope-note">'+(cap===null?'Full input. Large runs may take hours, especially with pairs.':strategy+'. Small samples may miss sparse targets.')+'</div></div>';
}
function liveJob(j){
  const running=j.status==='running', waiting=j.status==='queued', finished=j.status==='completed', failed=j.status==='failed';
  const pct=finished?100:Math.max(0,Math.min(99.99,Number(j.progress)||0));
  const label=finished?'100%':waiting?'Queued':failed?'Failed':running?pct.toFixed(2).replace(/\.?0+$/,'')+'%':'Checking…';
  const stages={reuse:'Reusing the built-in reference draw',select:'Selecting fragments',single:'Screening single enzymes',double:'Screening enzyme pairs',
    score_single:'Scoring single enzymes',score_double:'Scoring enzyme pairs',background:'Preparing reference statistics',
    tables:'Building rankings',report:'Preparing reports',zip:'Packaging results',complete:'Results ready'};
  const title=failed?(j.failure_code==='space'?'Not enough disk space for this run. Try a smaller sample.':j.message):
    waiting?(j.stage==='wait_memory'?'Waiting for available memory':'Waiting for an available worker'):finished?'Results ready':stages[j.stage]||j.message||'Checking status';
  const detail=j.unit==='bytes'?'bytes':j.unit==='products'?'valid fragments':j.stage==='select'?'parent rows scanned':'parent fragments processed';
  const fmt=n=>Number(n).toLocaleString('en-US');
  const s=j.run_scope;
  const scope=s?'<div class="scope-note">'+(s.selected<s.available?'<b>Sampled analysis</b> · '+fmt(s.selected)+' of '+fmt(s.available)+' parent fragments selected · '+esc(s.method)+'. Sparse targets may be missed.':'All '+fmt(s.available)+' submitted parent fragments selected.')+'</div>':'';
  const counts=running&&j.total>0?fmt(j.done)+' / '+fmt(j.total)+' '+detail:'';
  return '<div class="meter-head" role="status"><strong>'+esc(title)+'</strong><b translate="no">'+esc(label)+'</b></div>'+
    (failed?'':'<div class="progress-track" role="progressbar" aria-label="Overall stage progress" aria-valuemin="0" aria-valuemax="100" '+(running||finished?'aria-valuenow="'+pct+'"':'')+'><div class="progress-fill" style="width:'+pct+'%"></div></div>')+
    '<div class="meter-note">'+(counts?'<span translate="no">'+counts+'</span>':'')+
    (running?'<span>Overall estimate by stage · updates every 2 s</span>':waiting?'<span>'+(j.screen_slots?'Site limit · '+esc(j.screen_slots)+' simultaneous V5 jobs. ':'')+'Keep your private link.</span>':'')+'</div>'+scope;
}

function renderWorkspace(){
  const s=summary(),w=weights().final,count=Number(sampleCount()>0)+Number(s.enzymes>0)+Number(!!state.files.targets);return`${heading('CFDNA ENZYME SCREENING','cfDNA enzyme screening','Simulate digestion of your cfDNA fragments with single restriction enzymes or pairs. Rank candidates by global CpG representation and coverage of target CpGs and regions of interest.',`<div class="actions actions334">${state.example?'':`<button class="btn trial334" data-action="examples">${I('flask-conical')}Load mini trial</button>`}<button class="btn" data-action="preview">${I('circle-play')}Explore sample output</button></div>`)}<div class="work-grid"><section>${referenceCard()}<div class="section-head"><h2>Analysis inputs<span>${count} of 3 ready</span></h2></div>${state.example?'':menu336()}<div class="upload-grid${state.example?'':' inputs336'}">${FILES.filter(f=>f.key!=='fragments'&&(state.example||f.key!=='enzymes')).map(f=>state.example?`<article class="file-card builtin-card"><span class="file-ext">FIXED SYNTHETIC INPUT</span><h3>${f.name}</h3><p>${f.key==='enzymes'?'MspI and HhaI, individually and as a pair.':'120 CpG rows and three merged regions.'}</p><div class="default-file-links">${defaultLink(f.key,true)}</div></article>`:fileCard(f)).join('')}<article class="file-card builtin-card"><div class="file-card-head"><span class="file-icon">${I('sliders-horizontal')}</span><span class="file-ext">BUILT IN</span></div><h3>Analysis parameters</h3><p>Defaults are loaded. No YAML file needed.</p><div class="parameter-pills"><span>${value('fragment_selection.length_filter.min_length',100)}–${value('fragment_selection.length_filter.max_length',250)} bp</span><span>Read length ${value('read_length',150)} bp</span><span>V5 weights</span></div><a href="#weights" class="text-btn">Edit parameters${I('arrow-right')}</a></article></div><div class="helper-note">${I('info')}<span>Use 0-based, half-open target coordinates for the selected assembly. <a class="file-help" href="#guide">Input formats</a></span></div><div class="config-bar"><span class="config-symbol">${I('shield-check')}</span><div><h3>Private result link</h3><p><span id="retention-note">${retentionNotice(state.retentionHours)}</span></p></div></div><div class="form-message" id="run-message" role="status" style="margin-top:15px">${esc(state.runMessage)}</div></section><aside class="right-column"><div class="run-summary"><h2>Run settings</h2><div class="mode-label">Screening mode</div><div class="modes334"><label class="mode-check"><input type="checkbox" data-mode="single" ${value('pipeline.run_single',true)?'checked':''}>Single enzymes<span>SINGLE</span></label><label class="mode-check"><input type="checkbox" data-mode="double" ${value('pipeline.run_double',true)?'checked':''}>Enzyme pairs<span>DOUBLE</span></label></div>${fragmentEndSelect()}${capSelector()}<div class="counts334"><div class="summary-row"><span>Samples</span><strong>${s.samples||'—'}</strong></div><div class="summary-row"><span>Enzymes</span><strong>${s.enzymes||'—'}</strong></div><div class="summary-row"><span>Pairs</span><strong>${s.enzymes?(value('pipeline.run_double',true)?s.pairs:0):'—'}</strong></div></div><details class="review334"><summary>Final score weights</summary><div class="weight-track">${Object.values(w).map(v=>`<span style="width:${Math.max(0,Math.min(1,Number(v)||0))*100}%"></span>`).join('')}</div><div class="weight-legend"><span>Global <b>${(Number(w.global_cpg)*100).toFixed(0)}%</b></span><span>Target <b>${(Number(w.target_cpg)*100).toFixed(0)}%</b></span><span>ROI <b>${(Number(w.roi)*100).toFixed(0)}%</b></span></div></details><label class="consent"><input type="checkbox" id="data-consent" ${state.consent?'checked':''}><span>I am authorized to submit these data and understand the <a class="file-help" href="#privacy">privacy terms</a>.</span></label><button class="btn primary run-button" data-action="run" ${state.runBusy||!sampleCount()||issue336()||!state.files.targets||activeHealth()!=='ready'?'disabled':''}>${state.runBusy?'Submitting…':!sampleCount()?(state.sampleMode==='upload'?'Choose sample files':'Select a sample'):'Run analysis'}${I('arrow-right')}</button><div class="run-hint" role="status">${availabilityHint()}</div></div></aside></div>`;}
function weightGroup(g,w){const sum=Object.values(w).reduce((a,b)=>a+Number(b),0),valid=Object.values(w).every(v=>typeof v==='number'&&v>=0&&v<=1)&&Math.abs(sum-1)<=1e-6;return`<div class="weight-group"><div class="group-heading"><h3>${GROUP_LABELS[g]}</h3><span class="weight-sum ${valid?'':'invalid'}" data-sum="${g}">Σ ${sum.toFixed(2)}</span></div>${Object.entries(w).map(([k,v])=>`<div class="weight-row"><label for="w-${g}-${k}">${WEIGHT_LABELS[k]}</label><input id="w-${g}-${k}" type="number" min="0" max="1" step="0.01" value="${v??''}" data-weight="${g}.${k}" aria-label="${WEIGHT_LABELS[k]} weight"><input type="range" min="0" max="1" step="0.01" value="${v??0}" data-weight="${g}.${k}" aria-label="${WEIGHT_LABELS[k]} slider"></div>`).join('')}</div>`;}
const PARAMS=[['Minimum length (bp)','fragment_selection.length_filter.min_length',100],['Maximum length (bp)','fragment_selection.length_filter.max_length',250],['Read length (bp)','read_length',150],['Fragments per sample','pipeline.max_fragments',null],['Random seed','pipeline.random_seed',20260901],['ROI window size (bp)','scores.roi_bin_size',100],['Proximity scale (bp)','scores.proximity_tau',50],['Maximum paired enzymes','pipeline.max_double_enzymes',null],['Maximum enzyme pairs','pipeline.max_double_pairs',null]];
function renderWeights(){const w=weights(),errors=protocolErrors();return`${heading('ANALYSIS PARAMETERS','Analysis parameters','Set scoring weights and fragment filters for your analysis.',`<button class="btn" data-action="export-protocol">${I('download')}Export parameters</button>`)}<div class="settings-grid"><section>${['BS','CES','RES'].map(g=>weightGroup(g,w[g])).join('')}</section><section>${['group','final'].map(g=>weightGroup(g,w[g])).join('')}<div class="panel"><h2>Fragment selection & execution</h2><div class="parameter-grid">${PARAMS.map(([label,path,d])=>`<div><label class="field-label" for="p-${path}">${label}</label><input class="setting-input" type="number" min="1" step="1" id="p-${path}" data-param="${path}" value="${value(path,d)??''}" placeholder="Blank = no extra limit"></div>`).join('')}</div><label class="mode-check" style="margin-top:16px"><input type="checkbox" data-bool="fragment_selection.length_filter.enabled" ${value('fragment_selection.length_filter.enabled',true)?'checked':''}>Enable fragment length filter</label>${fragmentEndSelect()}<label class="field-label" for="sampling-mode">Sampling strategy</label><select id="sampling-mode" data-select="pipeline.sampling_mode"><option value="uniform" ${value('pipeline.sampling_mode','uniform')==='uniform'?'selected':''}>Uniform random (seeded)</option><option value="reservoir" ${value('pipeline.sampling_mode','reservoir')==='reservoir'?'selected':''}>Reservoir sampling (seeded)</option><option value="head" ${value('pipeline.sampling_mode','reservoir')==='head'?'selected':''}>First fragments (debug only, position biased)</option></select><label class="field-label" for="cut-reference">Cut-density reference</label><input id="cut-reference" class="setting-input" type="number" min="0.000000001" step="any" data-param="scores.cut_density_reference" value="${value('scores.cut_density_reference',.000001)}"><label class="mode-check" style="margin-top:16px"><input type="checkbox" data-bool="output.save_subfragments" ${value('output.save_subfragments',true)?'checked':''}>Save valid fragment coordinates</label><label class="mode-check"><input type="checkbox" data-bool="output.calculate_fragment_utilization" ${value('output.calculate_fragment_utilization',true)?'checked':''}>Calculate fragment utilization</label><p class="parameter-note">Choose 1–1,000,000 parent fragments per sample or leave blank to use every row. Both modes reuse the same draw.</p></div></section></div><div class="callout neutral">${I('info')}<span>Each weight group must sum to 1. Editing weights affects the next submitted job; existing results are never silently recalculated. <a href="#about">Read the scoring method</a>.</span></div><div class="panel"><div class="section-title-line"><div><h2>Reproducibility record</h2><span class="small-print">Generated from the controls above. Advanced values can also be edited below; no file upload is required.</span></div><button class="text-btn" data-action="reset-parameters">${I('rotate-ccw')}Restore defaults</button></div><details><summary class="small-print">Advanced parameter editor</summary><textarea class="yaml-editor" id="yaml-preview" spellcheck="false" aria-label="Advanced library protocol">${esc(serializeProtocol())}</textarea><button class="btn" data-action="apply-advanced">Apply advanced changes</button></details><div class="actions" style="margin-top:20px"><a href="#workspace" class="btn primary">Use these parameters${I('arrow-right')}</a><span class="form-message ${errors.length?'':'success'}" id="parameter-message" role="status">${errors.length?esc(errors.join(' ')):'Parameter checks passed.'}</span></div></div>`;}
function normalizeRows(rows){if(!rows.length)throw Error('No ranking rows were found.');return rows.map((r,i)=>{const name=r.enzyme||r.enzyme_name;if(!name||!String(r.FINAL_SCORE??'').trim()||!Number.isFinite(Number(r.FINAL_SCORE)))throw Error(`Invalid enzyme or FINAL_SCORE on row ${i+2}.`);return{...r,enzyme:name,mode:/^(double|dual)$/i.test(r.mode||'')||(!r.mode&&/[+&;]/.test(name))?'double':'single',FINAL_SCORE:Number(r.FINAL_SCORE)};}).sort((a,b)=>b.FINAL_SCORE-a.FINAL_SCORE).map((row,index)=>({...row,rank:index+1}));}
function fragmentCount(row) {
  const raw = String(row.fragment_number ?? '').trim();
  if (!/^\d+$/.test(raw)) return null;
  const count = Number(raw);
  return Number.isSafeInteger(count) ? count : null;
}

async function preview() {
  clearTimeout(state.pollTimer);
  state.job = null;
  state.jobKey = '';
  state.jobError = '';
  state.jobFiles = [];
  state.coverage = null;
  state.source = 'example';
  state.rows = [];
  state.view = 'results';
  render();
  try {
    const empty33=$('.result-empty h2');if(empty33)empty33.textContent='Loading the interactive V5 example…';
    const response = await fetch('/examples/screen-v30-results.zip');
    if (!response.ok) throw Error('The sample results could not be loaded.');
    const sample = new File([await response.blob()], 'screen-v30-results.zip');
    const {rows,coverage} = await readResultsFile(sample);
    const extra33=await fetch('/examples/coverage-v33.tsv').then(r=>r.ok?r.text():'').catch(()=>'');
    if(extra33){
      const hits=parseTSV(extra33).rows;
      for(const r of rows){
        const x=hits.find(x=>x.mode.toLowerCase()===r.mode && x.enzyme===r.enzyme);
        if(x)for(const k of ['CpG_hits','CpG_total','ROI_hits','ROI_total'])if(/^\d+$/.test(x[k]))r[k]=+x[k];
      }
    }
    if (location.hash !== '#example' || state.source !== 'example') return;
    state.rows = rows;
    state.coverage = coverage;
    state.filter = 'all';
    state.search = '';
    render();
  } catch (error) {const empty33=$('.result-empty h2');if(empty33)empty33.textContent='Example unavailable. Retry below.';toast(error.message); }
}

function shown() {
  return state.rows.filter(row => {
    const matchesMode = state.filter === 'all' || row.mode === state.filter ||
      (state.filter === 'zero' && fragmentCount(row) === 0);
    return matchesMode && row.enzyme.toLowerCase().includes(state.search.toLowerCase());
  });
}
const METRICS=['BS','BES','CES','CEES','RES','REES'];
function coord33(){
  const job=state.view==='results'&&state.job;
  const ref=job?state.jobAssembly:state.assembly;
  const sample=job?(state.submittedInputs?.jobId===state.job.job_id?state.submittedInputs.fullSample?.sample_id:null):
    state.view==='workspace'&&state.sampleMode==='builtin'&&!state.example?chosenSample()?.sample_id:null;
  // Only registered accessions and public assembly codes can leave the workbench.
  return '/validation/index.html?assembly='+(ref==='mm10'?'mm10':'hg38')+
    (/^(EE|SRR)\d+$/.test(sample||'')?'&sample='+encodeURIComponent(sample):'')+'#targets';
}
function evidence33(r,k) {
  const t=heatValue(r,k+'_total'), h=heatValue(r,k+'_hits'), f=heatValue(r,k==='CpG'?'CpG_target_coverage':'ROI_base_coverage');
  const hasCounts=Number.isSafeInteger(t)&&Number.isSafeInteger(h)&&h>=0&&t>=h;
  return {t,h,f,hasCounts,hit:hasCounts?h>0:f>0};
}
function rankChart(rows){return rows.slice(0,10).map(r=>`<div class="rank-line"><span class="mono" translate="no" title="${esc(r.enzyme)}">${esc(r.enzyme)}</span><div class="bar-bg"><div class="bar" style="width:${Math.max(0,Math.min(100,r.FINAL_SCORE))}%"></div></div><b>${esc(scoreText331(r.FINAL_SCORE,2))}</b></div>`).join('')+'<div class="chart-axis"><span>0</span><span>25</span><span>50</span><span>75</span><span>100</span></div>';}
const coverageMetrics = [
  ['Direct CpG coverage', 'TES_CpG_results.tsv', 'CpG_target_coverage'],
  ['ROI base coverage', 'TES_ROI_results.tsv', 'ROI_base_coverage']
];
function heatValue(row, metric) {
  const raw = row[metric];
  if (raw == null || String(raw).trim() === '') return null;
  const value = Number(raw);
  return Number.isFinite(value) ? value : null;
}

// Score view 33.2. The V5 rows, sort order, and exported columns remain untouched.
const efficiencyMetrics332 = new Set(['BES','CEES','REES']);
const labels331 = {
  BS:'Global CpG score', BES:'Global CpG efficiency score',
  CES:'Target CpG score', CEES:'Target CpG efficiency score',
  RES:'Region score', REES:'Region efficiency score', FINAL_SCORE:'Final score'
};
function scoreText331(n, digits) {
  if (n === 0) return '0';
  if (Math.abs(n)<0.0001) return n<0?'>−0.0001':'<0.0001';
  if (Math.abs(n)<0.1) return String(+n.toPrecision(2));
  return n.toFixed(digits);
}
// Match V5 config_weights.efficiency_scale. Keep raw log2 values in state and exports.
function efficiencyPoints332(log2) {
  const x = Math.max(-1020, Math.min(1020, log2));
  return 100 * (1 / (1 + 2 ** (-x)));
}
function scoreCell331(row,key,compact=false) {
  const raw=heatValue(row,key);
  const isEfficiency=efficiencyMetrics332.has(key);
  const notes=[labels331[key]];
  if(raw!==null) notes.push((isEfficiency?'V5 log₂ = ':'V5 = ')+String(+raw.toPrecision(7)));
  const group=(key==='CES'||key==='CEES')?'CpG':(key==='RES'||key==='REES')?'ROI':'';
  const e=group?evidence33(row,group):null;
  if(e?.hasCounts) notes.push(e.h+' / '+e.t+(group==='CpG'?' CpG rows hit':' merged regions hit'));
  if(e?.f!=null) notes.push((group==='CpG'?'Weighted CpG coverage ':'ROI window coverage ')+String(+(100*e.f).toPrecision(5))+'%');
  const points=raw!==null && isEfficiency ? efficiencyPoints332(raw) : raw;
  const result=(text,why='')=>({text,title:notes.concat(why?[why]:[]).join(' · '),value:why?null:points});
  if(raw===null) return result('—','Value unavailable');
  if(key==='FINAL_SCORE') return result(scoreText331(raw,2));
  if(fragmentCount(row)===0 && (isEfficiency||raw===0)) return result('—','No valid fragments');
  if(e?.hasCounts && !e.t && (isEfficiency||raw===0)) return result('—','No targets supplied');
  if(e?.hasCounts && e.t>0 && e.h===0 && !(e.f>0) && (isEfficiency||raw===0))
    return result(isEfficiency?'—':'No hit','No observed '+group+' hits in this run');
  if(isEfficiency && e && !e.hasCounts && e.f===0) return result('—','Zero recorded coverage. Target count unknown.');
  return result(scoreText331(points,compact?1:2));
}
function tableRows(){return shown().map(r=>`<tr><td class="numeric">${String(r.rank).padStart(2,'0')}</td><td class="mono" translate="no">${esc(r.enzyme)}</td><td><span class="mode-badge ${r.mode==='double'?'double':''}">${r.mode==='double'?'Pair':'Single'}</span></td><td class="numeric">${fragmentCount(r)===null?'—':fragmentCount(r)===0?'<span class="zero-fragments">0 · No valid fragments</span>':fragmentCount(r).toLocaleString('en-US')}</td>${[...METRICS,'FINAL_SCORE'].map(m=>{const view=scoreCell331(r,m);return `<td class="numeric" translate="no" title="${esc(view.title)}" style="${m==='FINAL_SCORE'?'font-weight:650;color:#1a6b48':''}">${esc(view.text)}</td>`}).join('')}</tr>`).join('')||'<tr><td colspan="11" class="empty-filter">No matching enzymes or pairs.</td></tr>';}
function heatmap(rows) {
  const ranges = {};
  for (const metric of METRICS) {
    let min = Infinity, max = -Infinity;
    for (const row of rows) {
      const {value}=scoreCell331(row,metric,true);
      if (value===null) continue;
      min = Math.min(min, value);
      max = Math.max(max, value);
    }
    ranges[metric] = {min, max};
  }
  function cell(row, metric) {
    const {value,title,text}=scoreCell331(row,metric,true);
    if (value===null) {
      return `<td><span class="heat-cell" translate="no" style="background:#f0f2f1;color:#52675e" title="${esc(title)}">${esc(text)}</span></td>`;
    }
    const {min, max} = ranges[metric];
    const t = max === min ? 0.5 : (value - min) / (max - min);
    const color = `hsl(139, ${12+t*16}%, ${96-t*47}%)`;
    return `<td><span class="heat-cell" translate="no" title="${esc(title)}" style="background:${color};color:${t > 0.65 ? '#fff' : '#34523d'}">${esc(text)}</span></td>`;
  }
  const headers = METRICS.map(m => `<th scope="col" translate="no" title="${labels331[m]}">${m}</th>`).join('');
  const body = rows.slice(0,10).map(row => `<tr><td translate="no">${esc(row.enzyme)}</td>${METRICS.map(m => cell(row,m)).join('')}</tr>`).join('');
  return `<div class="table-scroll"><table class="heat-table"><thead><tr><th>Candidate</th>${headers}</tr></thead><tbody>${body}</tbody></table></div>`;
}
function jobHash(){return 'job='+state.job.job_id+'&key='+state.jobKey+(state.jobAssembly==='mm10'?'&assembly=mm10':location.search?.includes('assembly=mm10')?'&assembly=hg38':'');}
function privateURL(){return state.job&&state.jobKey?location.origin+location.pathname+'#'+jobHash():'';}
function jobPath(){return (state.jobAssembly==='mm10'?'/api/mm10':'/api')+'/jobs/'+state.job.job_id;}
async function downloadSubmittedInputs() {
  const record = state.submittedInputs;
  if (!record || record.jobId !== state.job?.job_id) return;
  try {
    const {zipSync} = await import('/assets/vendor/zip-0.7.4.mjs');
    const archive = {};
    const hashes = {};
    for (const [name, file] of [['enzyme_input.tsv',record.enzymes],['targets.tsv',record.targets],['library_protocol.yaml',record.protocol]]) {
      const bytes = new Uint8Array(await file.arrayBuffer());
      archive[name] = bytes;
      const digest = await crypto.subtle.digest('SHA-256',bytes);
      hashes[name] = Array.from(new Uint8Array(digest), b => b.toString(16).padStart(2,'0')).join('');
    }
    const reference = record.synthetic
      ? {dataset:'cfreisd-mini-trial-v1', sample_manifest:'/examples/mini_manifest.json', bundle:'/downloads/cfREISD_mini_trial_v1.zip'}
      : record.cohortId ? {cohort_id:record.cohortId, reference:'hg38', source:'server-registered coordinate subset'}
      : record.fullSample ? {reference:record.assembly, source:'full server sample', ...record.fullSample}
      : {reference:record.assembly||'hg38', source:record.mode, sample_accession:record.accession, files:[]};
    if (reference.files) {
      for (const [i, file] of record.fragments.entries()) {
        const content=new Uint8Array(await file.arrayBuffer());
        const digest=await crypto.subtle.digest('SHA-256',content);
        reference.files.push({sample:i+1,name:file.name,sha256:Array.from(new Uint8Array(digest),b=>b.toString(16).padStart(2,'0')).join('')});
      }
    }
    const manifest = {job_id:record.jobId, reference, submitted_file_sha256:hashes};
    archive['input_manifest.json'] = new TextEncoder().encode(JSON.stringify(manifest,null,2));
    download('cfREISD_inputs_'+record.jobId+'.zip',zipSync(archive,{level:0}),'application/zip');
  } catch { toast('The input archive could not be created. Save the original TSV files and export your parameters.'); }
}

function downloadPanel(files) {
  if (!files.length) return '';
  const button = (file, label, style = '') =>
    `<button class="btn ${style}" data-server-file="${esc(file)}">${I('download')}${esc(label)}</button>`;
  const primary = [['results_bundle.zip', 'Download results ZIP'], ['combined_ranking.tsv', 'Full ranking TSV'], ['report.html', 'HTML report']];
  const quick = primary.filter(([file]) => files.includes(file));
  const other = files.filter(file => !quick.some(([name]) => name === file));
  return `<div class="result-downloads"><div class="actions">${quick.map(([file,label]) => button(file,label,file === 'results_bundle.zip' ? 'primary' : '')).join('')}</div>
    ${other.length ? `<details class="faq"><summary>Individual output files (${other.length})</summary><div class="download-list">${other.map(file => button(file,file)).join('')}</div></details>` : ''}</div>`;
}

function coverageCounts(table, column, ranking) {
  if (!table.header.includes(column)) return null;
  const seen = new Map(), pairs33=new Map(), kind33=column.startsWith('CpG')?'CpG':'ROI';
  for (const row of table.rows) {
    const raw = row[column];
    if (raw == null || String(raw).trim() === '' || !['SINGLE','DOUBLE'].includes(row.mode) || !row.enzyme) return null;
    const key = row.mode.toLowerCase() + '/' + row.enzyme;
    const value = Number(raw);
    if (!Number.isFinite(value) || value < 0 || value > 1 || seen.has(key)) return null;
    const h=row[kind33+'_hits'], t=row[kind33+'_total'];
    if(/^\d+$/.test(h)&&/^\d+$/.test(t)&&Number.isSafeInteger(+t)&&+h<=+t)pairs33.set(key,[+h,+t]);
    seen.set(key, value);
  }
  const values = ranking.map(row => seen.get(row.mode + '/' + row.enzyme));
  if (!values.length || values.some(value => value === undefined)) return null;
  ranking.forEach((row, index) => { row[column] = values[index];
    const pair=pairs33.get(row.mode+'/'+row.enzyme);
    if(pair){row[kind33+'_hits']=pair[0];row[kind33+'_total']=pair[1];} });
  return values.filter(value => value > 0).length;
}

function readBundleTables(archive) {
  const decode = new TextDecoder('utf-8', {fatal:true});
  const ranking = archive['combined_ranking.tsv'] || archive['enzyme_ranking.tsv'];
  if (!ranking) throw Error('Choose the results ZIP with a ranking TSV at its top level.');
  const rows = normalizeRows(parseTSV(decode.decode(ranking)).rows);
  const coverage = {};
  for (const [label, name, column] of coverageMetrics) {
    coverage[label] = archive[name] ? coverageCounts(parseTSV(decode.decode(archive[name])), column, rows) : null;
  }
  return {rows, coverage};
}

async function readResultsFile(file) {
  if (!/\.zip$/i.test(file.name)) {
    if (file.size > 20*1024*1024) throw Error('Import a summary ranking below 20 MB.');
    return {rows:normalizeRows(parseTSV(await file.text()).rows), coverage:null};
  }
  if (file.size > 128*1024*1024) throw Error('For ZIPs over 128 MB, extract and import the ranking TSV.');
  const {unzipSync} = await import('/assets/vendor/unzip-0.7.4.mjs');
  const tables = new Set(['combined_ranking.tsv','enzyme_ranking.tsv', ...coverageMetrics.map(([,name]) => name)]);
  const archive = unzipSync(new Uint8Array(await file.arrayBuffer()), {filter(entry) {
    if (!tables.has(entry.name)) return false;
    if (entry.originalSize > 20*1024*1024) throw Error('A summary table exceeds 20 MB.');
    tables.delete(entry.name);
    return true;
  }});
  return readBundleTables(archive);
}

function resultEvidence() {
  const zero = state.rows.filter(row => fragmentCount(row) === 0).length;
  const items = [];
  const scope33=state.job?.run_scope;
  const small33=state.source==='server'&&state.job?.job_id&&state.submittedInputs?.jobId===state.job.job_id&&
     state.submittedInputs.fullSample?.sample_id&&state.submittedInputs.fullSample.sample_id===chosenSample()?.sample_id&&state.assembly===state.jobAssembly&&state.sampleMode==='builtin'&&!state.example;
  const up33=small33&&scope33&&scope33.selected<scope33.available&&state.rows.some(r=>evidence33(r,'CpG').t>0&&!evidence33(r,'CpG').hit)
     ?[50000,200000].find(n=>n>scope33.selected&&n<=scope33.available):null;
  if (zero) items.push(`${zero} of ${state.rows.length} candidates produced no fragments passing the protocol filters. Raw scores are in the downloads.`);
  for (const [label, count] of Object.entries(state.coverage || {})) {
    const kind=label==='Direct CpG coverage'?'CpG':'ROI';
    if (state.rows.length && state.rows.every(row=>heatValue(row,kind+'_total')===0)) {
      items.push('No '+kind+' targets were supplied.');continue;
    }
    if (count === 0) items.push(label === 'Direct CpG coverage'
      ? `None of the ${state.rows.length} candidates covered a target CpG.`
      : `None of the ${state.rows.length} candidates overlapped the target regions.`);
    else if (count != null) items.push(`${label} in ${count} of ${state.rows.length} candidates.`);
  }
  if (state.coverage && Object.values(state.coverage).includes(0)) {
    items.push('Check that this target class was supplied and that its intervals use the sample assembly and overlap the sampled region.');
  }
  if (state.rows.some(r=>fragmentCount(r)>0&&evidence33(r,'CpG').t>0&&!evidence33(r,'CpG').hit))
    items.push('Sparse CpG hits? Check the reference and try a larger parent-fragment draw with the same settings. A sampled miss may change with depth.');
  if (!items.length) return '';
  return `<aside class="callout neutral result-evidence">${I('info')}<div class="coverage334"><strong>Target coverage</strong>${items.map(item => `<p>${esc(item)}</p>`).join('')}${up33?`<button class="btn" data-action="larger33" data-size="${up33}">Review ${up33.toLocaleString('en-US')} fragments in Analyze</button><p>Review the current form before submitting. This changes the draft only.</p>`:''}</div></aside>`;
}

function retentionNotice(hours){
 if(hours===1)return 'Job files are deleted one hour after the analysis finishes. Download your results within that hour.';
 if(hours===72)return 'This gateway retains job files for 72 hours from submission.';
 return 'The results page shows the download deadline for each job.';
}
function jobPanel(){if(!state.job)return'';const j=state.job;return`<div class="panel" id="job32"><div class="section-title-line"><h2>Analysis job <span class="mono help-badge">${esc(j.job_id)}</span></h2><button class="text-btn" data-action="refresh-job">${I('refresh-cw')}Refresh</button></div><div id="progress32">${liveJob(j)}</div>${state.jobError?`<div class="form-message">${esc(state.jobError)}</div>`:''}<div class="private-link"><input type="password" readonly autocomplete="off" aria-label="Private result link (hidden)" value="${esc(privateURL())}"><button class="btn" data-action="copy-job">${I('copy')}Copy private link</button></div><p class="sidenote">Save the private link now. You can close this tab and return to check your status. No email notification will be sent. Anyone with the complete link can access this job. ${retentionNotice(j.retention_hours)}${j.expires_at&&j.status==='completed'?' Download by '+esc(new Date(j.expires_at).toLocaleString())+' (local time).':''}</p>${state.submittedInputs?.jobId===j.job_id?'<button class="btn" data-action="save-inputs">'+I('download')+'Save submitted inputs (ZIP)</button>':''}${downloadPanel(state.jobFiles)}</div>`;}
function renderResults(){return`${heading('RESULTS & INTERPRETATION','Screening results','Compare candidate scores or import a saved ranking.',`<div class="actions"><label class="btn" role="button" tabindex="0" for="import-results">${I('upload')}Import ZIP or TSV</label><input type="file" id="import-results" accept=".zip,.tsv,.txt" hidden>${state.rows.length?'<button class="btn" data-action="export-results">'+I('download')+'Export ranking</button><span class="actions" id="ranking-figures"></span>':''}</div>`)}${recentJobs()}${jobPanel()}${state.rows.length?`${state.source==='example'?`<div class="callout">${I('flask-conical')}<span><strong>V5 example.</strong> Two synthetic samples, 1,000 input fragments. For workflow testing only. <a href="/examples/screen-v30-results.zip" download>Download original results ZIP</a> · <a href="/examples/coverage-v33.tsv" download>V33 hit counts</a> · <a href="/examples/screen-v30.json" target="_blank" rel="noreferrer">Run provenance</a> · <a href="/examples/screen-v30.tsv" download>Full ranking TSV</a>.</span></div>`:`<div class="callout neutral">${I('file-check-2')}<span>${state.source==='server'?'V5 job output':'Locally imported ranking'} · Values are read from the output file. Downloads retain the raw V5 scores. <a href="#guide">How to interpret these results</a>.</span></div>`}${resultEvidence()}<div class="metric-grid"><div class="metric-card"><small>Highest final score</small><strong class="mono">${esc(scoreText331(state.rows[0].FINAL_SCORE,2))}</strong><span translate="no">${esc(state.rows[0].enzyme)}</span></div><div class="metric-card"><small>Candidates compared</small><strong class="mono">${state.rows.length}</strong><span>Single enzymes & enzyme pairs</span></div><div class="metric-card"><small>Result source</small><strong style="font-size:20px">${state.source==='example'?'V5 example':state.source==='server'?'V5 service':'Local import'}</strong><span>${state.source==='example'?'Stored run on synthetic inputs':state.source==='server'?'Completed analysis job':'File stays in this browser tab'}</span></div></div><div class="chart-layout"><div class="panel"><div class="chart-title"><h3>Final score ranking</h3><small>FINAL_SCORE / 100</small></div><div class="rank-chart" id="rank-chart">${rankChart(shown())}</div></div><div class="panel"><div class="chart-title"><h3>Six score components</h3><small>Column-relative colors</small></div><span class="scrollhint334">Scroll sideways to see all scores</span><div id="heatmap" role="region" tabindex="0" aria-label="Six score components">${heatmap(shown())}</div><span class="input-hint">Scores use a 0–100 scale. For BES, CEES and REES, 50 is the baseline. Hover for raw values and hits. <a href="${coord33()}">Compare specified CpGs ↗</a></span></div></div><section class="panel"><div class="result-toolbar"><div class="segmented">${[['all','All'],['single','Single enzymes'],['double','Pairs'],...(state.rows.some(r=>fragmentCount(r)===0)?[['zero','No valid fragments']]:[])].map(([k,t])=>`<button data-filter="${k}" class="${state.filter===k?'active':''}">${t}</button>`).join('')}</div><div class="search-box">${I('search')}<input type="search" id="result-search" placeholder="Find an enzyme…" aria-label="Search enzymes" value="${esc(state.search)}"></div></div><span class="scrollhint334 allcols">Scroll sideways to see all columns</span><div class="table-scroll" role="region" tabindex="0" aria-label="All scores"><table><thead><tr><th class="numeric">Rank</th><th>Enzyme / pair</th><th>Mode</th><th class="numeric">Valid fragments</th>${[...METRICS,'FINAL_SCORE'].map(m=>`<th class="numeric" translate="no" title="${labels331[m]}">${m}</th>`).join('')}</tr></thead><tbody id="results-body">${tableRows()}</tbody></table></div></section><div class="callout neutral">${I('lightbulb')}<span>A high overall score depends on your targets, size selection and chosen weights. Compare the individual components before selecting a protocol; these rankings are not experimental validation.</span></div>`:state.job?'':`<div class="result-empty">${I('chart-no-axes-combined')}<h2>Your analysis results will appear here.</h2><p>Submit a job, return using a private result link, or import a results ZIP or ranking TSV.</p><div class="actions"><a href="#workspace" class="btn primary">Start an analysis${I('arrow-right')}</a><button class="btn" data-action="preview">Explore sample output</button></div></div>`}`;}
function renderGuide(){return`${heading('HELP & TUTORIAL','Run a screen and interpret the ranking','A browser-based workflow: select reference data, review or replace the default inputs, adjust optional parameters, then inspect your private results.',`<button class="btn primary" data-action="examples">${I('sparkles')}Load mini trial</button>`)}<div class="docs-grid"><section class="docs"><div class="panel"><h2>Quick start</h2><p class="tutorial-step"><strong>1. Choose a sample.</strong> Analyze opens on Upload my samples. Choose a BED3 file or switch to Built-in samples and choose a human cancer or mouse model. Review the enzyme selection and the target panel for your assembly.</p><p class="tutorial-step"><strong>2. Select Edit parameters on Analyze.</strong> Quick mode uses up to 10,000 randomly selected parent fragments per sample. Choose All fragments for an uncapped run. Small draws may miss target sites. The default protocol uses a 100–250 bp fragment filter, both-end matching, a 150 bp read length and 0.30 / 0.40 / 0.30 final weights. No library_protocol.yaml upload is needed.</p><p class="tutorial-step"><strong>3. Run analysis.</strong> Select single enzymes, enzyme pairs or both. Check the privacy terms, then submit. A private result link is created immediately when the service accepts the job.</p><p class="tutorial-step"><strong>4. Compare and download.</strong> Return to the result link to see queued, running or completed status. Inspect the ranking and heatmap, then use Download results ZIP to save all outputs. Before refreshing the original submission tab, use Save submitted inputs (ZIP) to retain the exact enzyme table, target table and YAML with their checksums. The input archive identifies the selected dataset; save the synthetic trial bundle separately if applicable.</p><div class="actions"><button class="btn" data-action="preview">Open interactive sample output${I('arrow-right')}</button><button class="btn" data-action="download-examples">${I('download')}Download mini trial</button></div><p class="sidenote">The sample output comes from a reproducible V5 run on the bundled synthetic fixture. It is a stored example, separate from live job submission, and is not independent scientific validation.</p></div><div class="panel"><h2>1 · Reference datasets</h2><p><a class="file-help" href="/data/reference_source_catalog.json" target="_blank" rel="noreferrer">Browse the source candidate catalogue</a> · <a class="file-help" href="/data/hg38_plasma_download_inventory.tsv" download>Download the hg38 inventory by condition (TSV)</a>. This catalogue is metadata only; it does not indicate website readiness. <a class="file-help" href="/downloads/cfREISD_validation_update_v2.3.zip" download>Operator validation update</a>.</p><p>For a built-in run, choose the assembly and sample. Mouse offers three mm10 host models. For an upload, supply one fragment file per sample.</p><p>The first public-data trial uses FinaleDB entries EE87893/EE87894 (gastric cancer) and EE87920/EE87921 (healthy). These are processed blood-plasma WGS fragment coordinates on hg38. Small coordinate-prefix subsets are deliberately non-representative and serve only to test the pipeline. Provider records are not automatically independent participants.</p><p>Source: <a href="https://finaledb.gitbook.io/finaledb-documentation" target="_blank" rel="noreferrer">FinaleDB processing documentation</a>; <a href="https://www.nature.com/articles/s41586-019-1272-6" target="_blank" rel="noreferrer">Cristiano et al., 2019</a>. Original sequence access and public de-identified fragment access are different.</p><h3>Internal fragment format</h3><p>The operator prepares one indexed file per reference sample, using BED-like tab-separated coordinates with one physical fragment per row. The first three columns are chromosome, start and end; a header row is optional. Additional columns are ignored. Both plain text and gzip-compressed files are accepted. The gateway sorts the coordinates without deduplication and automatically creates the indexed BGZF file required by V5.</p><div class="formula">chrom\tstart\tend<br>chr1\t0\t720<br>chr1\t240\t960</div><p>Coordinates are 0-based and half-open: start is included, end is excluded. Duplicate rows represent separate physical input fragments and are retained. Do not encode multiplicity in a count column.</p><p>The simulator reads recognition motifs from the reference sequence. Fragment coordinates alone do not supply donor-specific sequence or methylation. This human workspace uses hg38 chr1–chr22, chrX and chrY. The sample library also supports mm10 chr1–chr19, chrX and chrY. Other contigs are excluded during preparation. No server filesystem paths are requested from visitors.</p><a class="file-help" href="/examples/example_fragments.tsv" download>Download a fragment-format example</a></div><div class="panel"><h2>2 · Candidate enzymes</h2><p>Open the selection menu to search 40 enzymes by name or recognition sequence. The default 19 give 171 pairs when unrestricted. Choose <strong>Add enzyme</strong> for a custom name, recognition site and 5′ cut. Try the DraI template. The added enzyme is selected immediately. See <a href="/guide.html#enzyme-catalog">catalog sources and limitations</a>.</p><p>Use Import TSV to replace the selection. Include enzyme_name and recognition_sequence. The optional enabled column accepts TRUE/FALSE, 1/0 or YES/NO. The caret marks the cut.</p><div class="formula">enzyme_name\trecognition_sequence\tenabled<br>MspI\tC^CGG\tTRUE<br>HhaI\tGCG^C\tTRUE</div><p>Names must be unique and cannot contain +. With n enabled enzymes, the unrestricted paired mode evaluates n(n−1)/2 pairs. Your optional paired-enzyme or pair-count settings can deliberately reduce this number. The updated gateway has no fixed count cap.</p>${defaultLink('enzymes')}</div><div class="panel"><h2>3 · Target sites and regions</h2><p>Required columns are chrom, start, end and target_type. Use CpG for a target CpG and ROI for a region of interest. target_id and weight are optional; the examples include them for traceability. Match the reference used by the fragment datasets.</p><p>The 18 built-in human samples share a workflow panel of 2,339 reference CpGs and 149 regions defined before digestion. Uploaded human samples start with 2,400 hg38 CpG islands and one reference CpG per island. The mouse panel contains 2,010 islands and one CpG per island. <a class="file-help" href="/fragment-library/compatibility.html">Review sample-by-sample overlap with this panel</a>. The older two-sample trial uses the three UCSC hg38 CpG islands wholly within the first 250 kb of chr1, plus all 245 reference CG dinucleotides inside them. Intervals are 0-based and end-exclusive. Each CpG spans both bases and each row has weight 1. UCSC and Ensembl forward sequences matched across all three islands. The targets were selected by genomic coordinates, independently of candidate scores. This is a small workflow example. Coverage depends on your cfDNA fragment subset.</p>${defaultLink('targets')} · <a class="file-help" href="/examples/hg38_defaults_provenance.json">Sources, coordinates and checksums</a><p>The synthetic mini trial uses a separate artificial reference and its own target file.</p>${defaultLink('targets',true)}</div><div class="panel"><h2>Read the example results</h2><p>With the bundled default parameters, MspI+HhaI ranks first (76.56), followed by MspI (70.52) and HhaI (69.94). The pair retains 5,090 simulated fragments compared with 2,094 for MspI. One original molecule can produce several retained fragments. Use the mode filters to inspect singles or pairs.</p><p><a class="file-help" href="#example">Open the interactive ranking</a> · <a class="file-help" href="/examples/screen-v30.tsv" download>Download the underlying TSV</a></p><p><a href="/guide.html#ranking">Read the score table and review zero-overlap checks</a>.</p><h3>Score definitions</h3><div class="table-scroll"><table><thead><tr><th>Field</th><th>Interpretation</th></tr></thead><tbody><tr><td>BS / BES</td><td>Global CpG base score / efficiency score.</td></tr><tr><td>CES / CEES</td><td>Target CpG base score / efficiency score.</td></tr><tr><td>RES / REES</td><td>ROI base score / efficiency score.</td></tr><tr><td>FINAL_SCORE</td><td>A weighted 0–100 composite; higher is preferred under the selected configuration.</td></tr><tr><td>FU_* fields</td><td>V5 fragment-utilization outputs, when emitted by the installed engine.</td></tr></tbody></table></div><p style="margin-top:15px">All six columns show scores from 0 to 100. For BES, CEES and REES, 50 means the model baseline. Half the baseline scores 33.33 and double scores 66.67. These scores measure relative efficiency, not percentage coverage. Hover over a cell to see its raw value. Downloads retain the V5 log₂ values. A gray No hit marks zero recorded hits. A dash marks a missing or inapplicable value.</p><p>Check target coverage, fragment utilization and the number of valid fragments alongside the final ranking. Compare candidates within the same input and parameter setting. A row with zero valid fragments has no retained product under the selected protocol, even if the weighted score is positive. A dash means the count was unavailable. The target coverage check reads direct overlap metrics from the completed job. If coverage is zero, compare the target build and genomic intervals with the retained fragments. On the small public trial the targets can lie entirely outside the sampled region.</p></div><div class="panel"><h2>Limits & troubleshooting</h2><p>The current <a class="file-help" href="/downloads/cfREISD_gateway_v2.4.zip" download>screening gateway update</a> removes fixed enzyme-count and pair-count caps. For example, 46 enabled enzymes generate 1,035 unordered pairs. Including the 46 single enzymes gives 1,081 candidates. Leave Maximum paired enzymes and Maximum enzyme pairs blank in Parameters to use all candidates; enter values only to deliberately restrict your own run. The selected cohort displays the active backend limits, including when an older gateway is still installed.</p><p>Current gateway defaults: 16 samples, 20 MB per file, 30 MB total compressed upload and 100 MB expanded text per fragment file. It accepts up to 1,000,000 rows per sample. Long jobs run asynchronously.</p><details class="faq"><summary>Why is live analysis unavailable?</summary><p>The site checks the analysis service before accepting jobs. A connection or backend outage can temporarily prevent submission and downloads. Parameter editing, local ranking import and stored example output remain available. Check availability again before submitting.</p></details><details class="faq"><summary>Why was my input rejected?</summary><p>Check tab separators, required headers, integer coordinates, matching reference builds, canonical contig names and cut-site notation. Every weight group must sum to one.</p></details><details class="faq"><summary>Can I upload a YAML file?</summary><p>No protocol upload is required. Parameters are editable in the browser and a generated YAML record is attached to each job. Export it if you need a local reproducibility record.</p></details><details class="faq"><summary>Can someone else see my results?</summary><p>Jobs are not publicly listed. The complete private link is the access credential. Share it only with people you authorize. The link expires with the stored outputs. Check the download deadline on the job page.</p></details></div></section><aside class="docs-aside"><div class="panel quick-links"><h2>Try & download</h2><a href="/guide.html">User guide and coverage controls</a><a href="/downloads/cfREISD_mini_trial_v1.zip" download>Mini trial bundle · 8 KB${I('download')}</a><a href="#example">Interactive sample output${I('arrow-up-right')}</a><a href="/examples/example_fragments.tsv" download>Fragment example${I('download')}</a><a href="/examples/enzyme_input.tsv" download>Mini trial enzyme file${I('download')}</a><a href="/examples/targets.tsv" download>Target example${I('download')}</a><a href="/examples/screen-v30.tsv" download>Actual V5 example ranking TSV${I('download')}</a><a href="#weights">Edit parameters${I('arrow-up-right')}</a></div><div class="panel"><h2>Example provenance</h2><p>The mini trial contains two synthetic samples (500 physical fragments each), two enzymes, 120 target CpGs and nine ROIs. The complete trial bundle is about 8 KB compressed. The bundled example reference contains programmed restriction motifs on artificial canonical contigs.</p><p>They are not patient data, an experimental benchmark, or validation of scoring performance.</p></div><div class="callout neutral">${I('shield-check')}<span>No registration, email form, analytics script, application cookies or browser storage is used. See <a href="#privacy">data handling</a> before uploading.</span></div></aside></div>`;}
const profile335B64='eyJhdXRob3JzIjoiRGFvZGUgQmFvLCBNaWFvbWlhbyBZYW4sIFh1ZWd1YW5nIFN1biIsImluc3RpdHV0aW9uIjoiSW5zdGl0dXRlIG9mIEhlYWx0aCBhbmQgTWVkaWNpbmUsIEhlZmVpIENvbXByZWhlbnNpdmUgTmF0aW9uYWwgU2NpZW5jZSBDZW50ZXIsIEhlZmVpLCBDaGluYS4iLCJjb250YWN0IjoiWHVlZ3VhbmcgU3VuIiwiZW1haWwiOiIyNDMwNDUzNjYxQHFxLmNvbSIsIm1haW50YWluZXIiOiJEYW9kZSBCYW8iLCJ5ZWFycyI6InBsYW5uZWQiLCJkb2kiOiIiLCJ1cGRhdGVkIjoiMjAyNi0xMi0yMSJ9';
function publicProfile335(){
 const p=JSON.parse(new TextDecoder().decode(Uint8Array.from(atob(profile335B64),x=>x.charCodeAt(0))));
 const plan=p.years==='planned'?'The project team plans to maintain this service for at least five years after publication.':'Contact the maintainer for the current support period.';
 return `<section class="panel profile335" aria-labelledby="authors335">
 <div class="head335"><h2 id="authors335">Authors &amp; support</h2><small>Updated ${esc(p.updated)}</small></div>
 <div class="cols335"><div><h3>Authors</h3><p translate="no">${esc(p.authors)}</p><p class="mut335">${esc(p.institution)}</p></div>
 <div><h3>Correspondence</h3><p translate="no">${esc(p.contact)}</p><a class="mail335" translate="no" href="mailto:${esc(p.email)}">${esc(p.email)}</a></div>
 <div><h3>Maintenance</h3><p translate="no">${esc(p.maintainer)}</p><p class="mut335">${plan}</p></div></div>
 <div class="foot335"><span>Web V33.6 · Server V33 · Engine V5</span>${p.doi?`<a href="https://doi.org/${esc(p.doi)}" rel="noopener noreferrer" target="_blank">Code archive · ${esc(p.doi)}</a>`:''}</div>
 <p class="mut335">For help, include the page, browser and error message. Keep private result links, access keys and sample data out of email.</p>
 </section>`;
}
function renderAbout(){return`${heading('METHOD & AVAILABILITY','Methods & contact','Project contacts, scoring and validation status.')}${publicProfile335()}<div class="docs-grid"><section class="docs"><div class="panel"><h2>Scope and workflow</h2><p>cfREISD is intended for restriction enzyme screening using cfDNA fragment coordinates, enzyme recognition sites and genomic targets. It supports single-enzyme candidates and pairwise enzyme combinations. The legacy example uses hg38. The browser digestion tool supports hg38 and mm10. The workspace offers full mouse V5 ranking when the mm10 worker is ready. Each of the 21 small workflow examples passed a species-matched local V5 check. The main workbench reads full processed library counts from the server. Check the sampling limits for each job. The older two-sample example uses 4,000 hg38 fragments from two gastric cancer plasma samples (EE87893 and EE87894). The source files were sampled in coordinate order. This example can exercise a user’s enzyme and target settings; its genomic span limits interpretation.</p><p>The integration gateway selects validated server-side reference fragments, generates an internal sample manifest and calls the installed V5 digestion and scoring modules. Raw V5 features are retained. The wrapper then applies the selected score weights, merges rankings and generates figures and a report.</p><p>This site does not claim a new validated predictor or clinical decision tool. The scientific engine has not been independently audited in this deployment.</p></div><div class="panel"><h2>Weighted scoring</h2><p>Let r(x,a) = max(x,0) / (max(x,0) + a), and let E(x) = 1 / (1 + 2^(−x)). For global, target and ROI groups, the base scores are:</p><div class="formula">BS = 100 × [w₁ r(CpG enrichment,1) + w₂ r(cut density,d₀) + w₃ pass rate]<br>CES = 100 × [w₁ target CpG coverage + w₂ target accessibility]<br>RES = 100 × [w₁ ROI base coverage + w₂ ROI CpG coverage + w₃ ROI window hit rate]</div><p>For each raw log₂ efficiency x in the V5 files (BES, CEES or REES), the interface shows 100 × E(x) points. For each group, G = a × base score / 100 + b × E(x). Use the raw value for x to avoid applying E twice. The final score is:</p><div class="formula">FINAL_SCORE = 100 × [f_global G_global + f_target G_target + f_ROI G_ROI]</div><p>Defaults: BS 0.60/0.25/0.15; CES 0.70/0.30; RES 0.60/0.25/0.15; within-group base/efficiency 0.70/0.30; final global/target/ROI 0.30/0.40/0.30. The cut-density reference d₀ defaults to 10⁻⁶.</p><p>These equations describe the configurable wrapper checked against its source. Definitions and validation of the underlying raw efficiency features remain the responsibility of the V5 method documentation.</p><a class="btn" href="#weights">Edit scoring weights${I('arrow-right')}</a></div><div class="panel"><h2>Availability & validation</h2><div class="readiness"><div class="readiness-row"><span>Public HTTPS interface</span><span class="ready-badge">Implemented</span></div><div class="readiness-row"><span>Editable defaults, English help and local results</span><span class="ready-badge">Implemented</span></div><div class="readiness-row"><span>Anonymous submission & private result-link integration</span><span class="ready-badge">Implemented</span></div><div class="readiness-row"><span>Production V5 connection</span><span class="ready-badge ${state.health==='ready'?'':'pending'}">${state.health==='ready'?'Service reachable':state.healthMessage?.startsWith('Live analysis is not configured.')?'Not configured':'Connection unavailable'}</span></div><div class="readiness-row"><span>Local V5 mini trial on synthetic inputs</span><span class="ready-badge">Operator run passed</span></div><div class="readiness-row"><span>Public submission and download workflow</span><span class="ready-badge">Mini trial passed</span></div><div class="readiness-row"><span>Independent scientific validation</span><span class="ready-badge pending">Not completed</span></div><div class="readiness-row"><span>Method paper</span><span class="ready-badge pending">Not yet linked</span></div></div><p style="margin-top:17px">The synthetic reproducibility check uses two libraries of 500 fragments each. With both cut ends required, the paired digest yields 5,090 products. The engine checks the reference context at each original endpoint. An endpoint that matches a cut contributes to the simulated digest. <a href="/examples/screen-v30.json">Protocol and input checksums</a> · <a href="#example">Interactive results</a>. This checks the workflow. Biological performance still requires independent validation.</p></div><div class="panel"><h2>Evidence and limitations</h2><p>The <a class="file-help" href="#example">interactive example</a> shows stored output. To repeat the calculation on this server, choose Load mini trial on the Analyze page. The <a class="file-help" href="/guide.html#ranking">user guide</a> explains how to interpret scores and download the raw values.</p><p>In a public workflow check on 15 December 2026, two human and two mouse jobs ran concurrently. Each used 10,000 sampled fragments and returned 190 candidates. This checks job processing and display. It does not establish biological accuracy or performance on complete libraries.</p><p>Use the results for research. Rankings depend on the input fragments, target coordinates and protocol. Independent validation and comparisons with alternative methods are still needed.</p></div></section><aside class="docs-aside"><div class="panel"><h2>Software availability</h2><p>See <a href="#privacy">software licensing and scope</a>. The downloads below contain earlier gateway releases. They do not include the engine or a complete archive of the current deployment.</p><div class="quick-links"><a href="/downloads/cfREISD_public_gateway_v2.2.zip" download>Operator integration package${I('download')}</a><a href="/downloads/cfREISD_cloud_gateway_v2.5.zip" download>Cloud gateway v2.5 update${I('download')}</a><a href="#privacy">Privacy & retention${I('arrow-up-right')}</a></div></div><div class="panel"><h2>Service check</h2><p>${activeHealth()==='ready'?'The configured backend responds to its health check. This is an availability check, not validation of scientific results.':'The latest health check did not confirm a live connection. Use Check availability to retry.'}</p><button class="btn" data-action="health">${I('refresh-cw')}Check availability</button></div></aside></div>`;}
function renderPrivacy(){return`${heading('PRIVACY & LICENSE','Public access. Private analysis jobs.','Review access terms, software licensing and how we handle your files.')}<section class="docs" style="max-width:900px"><div class="panel terms333"><h2>Access and software license</h2><p><strong>Online service.</strong> You can run cfREISD and download results free of charge for non-commercial use. No account or email address is required.</p><p><strong>Web interface and integration wrapper.</strong> The license linked above allows reuse, modification and distribution, including commercial use of the covered code. Keep the copyright and permission notices with copies or substantial portions of that code.</p><p>Copyright (c) 2026 cfREISD web application contributors</p><details><summary>Read the full notice</summary><pre>MIT License

Copyright (c) 2026 cfREISD web application contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the &quot;Software&quot;), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED &quot;AS IS&quot;, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

Scope: this license covers this web application and its newly authored
integration wrapper. The separately installed V5 scientific engine and
third-party dependencies retain their own licenses. No license is inferred
for scientific engine source that is not distributed in this package.</pre></details><p><strong>Separate terms.</strong> The V5 scientific engine, third-party software and reference datasets retain their own terms. This MIT notice covers only the web interface and the integration wrapper. It does not grant rights to submitted files.</p><p><a href="#about">Methods and available software</a> &nbsp;·&nbsp; <a href="https://opensource.org/license/mit" rel="noreferrer noopener" target="_blank">MIT terms at OSI</a></p></div><div class="panel"><h2>Data handling</h2><p>The specified CpG comparison reads local BED and coverage files in your tab. If you choose a registered library and confirm, its ID, the reference and your CpG coordinates are sent to the server for a transient count. This lookup has no saved job or private link. Download the table before leaving. Do not submit identifying or restricted human data.</p><p>Files stay in the current browser tab until you submit an analysis. A local ranking import is processed in the browser. Pressing Run analysis sends the selected built-in or uploaded fragment data (or the registered trial identifier), enzyme definitions, targets and generated parameters over HTTPS. For the older registered cohort the gateway reads its preinstalled reference samples. The synthetic mini trial sends its bundled artificial input files.</p><p>Accepted jobs receive an unlisted private result link. Its random job identifier and cryptographic access key protect status and output requests. The key is carried in the URL fragment. Copy private link copies the complete link. It is not an account, registration or email-based login.</p><p>Anyone with the full link can access that job. Do not post it publicly. There is no public job listing, and one job's key cannot authorize another job.</p><h3>Retention</h3><p>${retentionNotice(state.retentionHours)} Expiry applies to uploaded files, temporary files and outputs in the server's job directory. Each private link follows its original job deadline. Downloaded copies and separately created backups have their own lifetimes.</p><h3>Sensitive information</h3><p>Use de-identified research files only. Do not submit identifiable human genetic or clinical information to this service. This service is not approved for sensitive data. For questions, see <a href="#about">Authors &amp; support</a>. Do not email private links or sample files.</p></div><div class="panel"><h2>Browser privacy</h2><p>The application does not set cookies, use localStorage or sessionStorage, include third-party analytics, or embed tracking scripts. Application assets are served from this site. Standard hosting infrastructure may keep operational access logs; the interface does not claim a separate audit of the hosting provider.</p><p>Inputs and parameters in the browser are cleared when the page is refreshed. Save your private result link and export parameters when needed. Files already submitted to the service follow its retention policy.</p></div></section>`;}
function render(update){
  nav();
  if (update && state.view==='workspace' && ($('#sample-species') || (update==='selection' && $('#enzyme336'))) && !state.example) {
    const next = document.createElement('template');
    next.innerHTML = renderWorkspace();
    const get = selector => $(selector, next.content);
    const copyContent = selector => {
      const current = $(selector), incoming = get(selector);
      if (current && incoming) current.replaceChildren(...incoming.childNodes);
    };
    const copyLink = selector => {
      const current = $(selector), incoming = get(selector);
      if (current && incoming) current.href = incoming.href;
    };

    // Keep the form controls mounted while sample data and service status arrive.
    if (update === 'assembly' || update === 'catalog') {
      const menu = $('#panel-sample'), options = get('#panel-sample');
      if (menu && options) {
        menu.replaceChildren(...options.children);
        menu.value = state.accession;
        menu.disabled = options.disabled;
      }
    }
    if (['assembly','catalog','sample'].includes(update)) {
      copyContent('#sample-description');
      copyLink('.cohort-foot a[href*="source="]');
      $('#data-consent').checked = state.consent;
      $('#run-message').textContent = state.runMessage;
      if (update === 'assembly') {
        const gastric = $('[data-action="sample-registered"]');
        if (gastric) {
          gastric.disabled = state.assembly !== 'hg38';
          gastric.title = gastric.disabled ? 'Human hg38 cohort' : '';
        }
        const upload = $('.sample-upload');
        if (upload) upload.replaceWith(get('.sample-upload'));
      }
    }
    if (update === 'assembly' || update === 'targets' || update === 'enzymes') {
      const card = update === 'enzymes' ? '#enzyme336' : '.file-card[data-drop="targets"]';
      const current = $(card);
      if (current) current.replaceWith(get(card));
    }
    for (const selector of ['.section-head h2 span','#retention-note']) {
      const current = $(selector), incoming = get(selector);
      if (current && incoming && current.textContent !== incoming.textContent) current.textContent = incoming.textContent;
    }
    const counts = $$('.summary-row strong',next.content);
    $$('.summary-row strong').forEach((node,index) => {
      if (counts[index] && counts[index].textContent !== node.textContent) node.textContent = counts[index].textContent;
    });
    note336();
    const button = $('.run-button'), incoming = get('.run-button');
    button.disabled = incoming.disabled;
    if (button.textContent !== incoming.textContent) copyContent('.run-button');
    const hint = $('.run-hint');
    if (hint.textContent !== get('.run-hint').textContent) copyContent('.run-hint');
    icons();
    return;
  }
$('#main').innerHTML=({workspace:renderWorkspace,weights:renderWeights,results:renderResults,guide:renderGuide,about:renderAbout,privacy:renderPrivacy}[state.view]||renderWorkspace)();note336();icons();if(state.view==="results"&&state.rows.length)rankingFigureControls();}
function rankingFigureControls(){
 const node=document.getElementById('ranking-figures');
 if(!node)return;
 import('/assets/research-figure.mjs').then(({chartControls})=>chartControls(node,()=>({
   name:'cfREISD_V5_ranking',title:'V5 final score (out of 100)',axisMax:100,
   subtitle:'First 10 candidates in the current selection',rows:shown().slice(0,10).map(row=>[row.enzyme,row.FINAL_SCORE])
 }))).catch(()=>{node.textContent='Figure controls unavailable.';});
}
function go(view){if(location.hash==='#'+view){state.view=view;render();}else location.hash=view;}
function updateResults(){if(!$('#results-body'))return;$('#results-body').innerHTML=tableRows();$('#rank-chart').innerHTML=rankChart(shown());$('#heatmap').innerHTML=heatmap(shown());$$('[data-filter]').forEach(b=>b.classList.toggle('active',b.dataset.filter===state.filter));}
function validInputChrom(chrom){
  return /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/.test(chrom) && (state.example || state.assembly!=='mm10' || !/^chr2[0-2]$/.test(chrom));
}
function validateFragments(text){const lines=text.replace(/^\uFEFF/,'').trim().split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith('#'));if(!lines.length)throw Error('The fragment file is empty.');const head=lines[0].split('\t')[0].toLowerCase();if(['chrom','chromosome','chr'].includes(head))lines.shift();if(!lines.length)throw Error('The fragment file contains only a header.');for(let i=0;i<lines.length;i++){const c=lines[i].split('\t');if(c.length<3||!validInputChrom(c[0])||!/^\d+$/.test(c[1])||!/^\d+$/.test(c[2])||Number(c[2])<=Number(c[1]))throw Error(`Invalid fragment coordinate on data row ${i+1}. Use canonical contigs and 0-based half-open intervals.`);}if(lines.length>1000000)throw Error('The limit is 1,000,000 fragments per sample.');return lines.length;}
async function readInput(key, files) {
if(key!=='fragments'&&files.length!==1)throw Error('Choose one file for this input.');if(key==='fragments'&&files.length>16)throw Error('A maximum of 16 samples is supported.');if(files.some(f=>f.size===0||f.size>20*1024*1024))throw Error('Each file must be non-empty and no larger than 20 MB.');let parsed=null;if(key==='fragments'){for(const f of files){const signature=new Uint8Array(await f.slice(0,2).arrayBuffer());if(signature[0]!==0x1f||signature[1]!==0x8b)validateFragments(await f.text());}}else{parsed=parseTSV(await files[0].text());const cols=key==='enzymes'?['enzyme_name','recognition_sequence']:['chrom','start','end','target_type'];for(const c of cols)if(!parsed.header.includes(c))throw Error('Missing required column: '+c);if(!parsed.rows.length)throw Error('No data rows were found.');if(key==='enzymes'){if(parsed.rows.some(r=>!r.enzyme_name||r.enzyme_name.includes('+')||!r.recognition_sequence||!/^(true|false|0|1|yes|no|y|n)$/i.test(r.enabled??'TRUE')))throw Error('Check enzyme names, recognition sequences and enabled values.');if(new Set(parsed.rows.map(id336)).size!==parsed.rows.length)throw Error('Enzyme names must be unique, ignoring case.');
for (const r of parsed.rows) {
  const name=id336(r), seq=r.recognition_sequence.toUpperCase();
  const site=seq.replace(/6MA/g,'A').replace(/[45]MC/g,'C');
  const ref=byName336.get(name)||(name==='drai'?'TTT^AAA':null);
  if(ref && site!==ref)throw Error('Check '+r.enzyme_name+'. The catalog site is '+ref+'.');
  if(!/^[ACGTRYSWKMBDHVN]*\^[ACGTRYSWKMBDHVN]*$/.test(site)&&!/^((?:\(-?\d+\/-?\d+\))?[ACGTRYSWKMBDHVN]+(?:\(-?\d+\/-?\d+\))?)$/.test(site))throw Error('Check recognition site for '+r.enzyme_name+'. Use IUPAC letters and a valid V5 cut marker.');
  if(seq==='^'||(yes336(r)&&!/[\^(]/.test(seq)))throw Error('Specify a cut position for '+r.enzyme_name+', for example C^CGG.');
}const enabled=parsed.rows.filter(r=>/^(true|1|yes|y)$/i.test(r.enabled??'TRUE'));if(!enabled.length)throw Error(`Parsed ${parsed.rows.length} enzyme rows, but 0 are enabled. Set enabled to TRUE for the candidates to run.`);}else if(parsed.rows.some(r=>!validInputChrom(r.chrom)||!/^\d+$/.test(r.start)||!/^\d+$/.test(r.end)||Number(r.end)<=Number(r.start)||!['CpG','ROI'].includes(r.target_type)))throw Error('Targets need canonical contigs, valid integer intervals and CpG or ROI target types.');}
  return {files,parsed};
}

function checkUploadSize(inputs) {
  const total=Object.values(inputs).flatMap(item=>item.files).reduce((bytes,file)=>bytes+file.size,0);
  if(total>30*1024*1024-20000) throw Error('The combined upload must remain below 30 MB, including parameters.');
}

async function takeFiles(key,input,{renderAfter=true}={}) {
  const files=Array.from(input||[]);
  if (!files.length || state.example) return;
  const revision=++inputRevisions[key];
  if(key==='enzymes')pending336=revision;
  try {
    const item=await readInput(key,files);
    if(revision!==inputRevisions[key]) return;
    checkUploadSize({...state.files,[key]:item});
    state.files[key]=item;delete state.errors[key];
  } catch(error) {
    if(revision!==inputRevisions[key]) return;
    if(key!=='enzymes')delete state.files[key];state.errors[key]=files[0].name+': '+error.message;
  }
  if(key==='enzymes'&&pending336===revision)pending336=false;
  state.runMessage='';
  state.consent=false;
  if(renderAfter && state.view==='workspace') render();
}
async function examples() {
  const current=reserveInputGroup();
  try {
    const response=await fetch('/examples/mini_manifest.json');
    if(!response.ok) throw Error('Could not load the mini trial manifest.');
    const manifest=await response.json();
    const [fragmentFiles,enzymes,targets]=await Promise.all([
      Promise.all(manifest.samples.map(async sample=>{
        const r=await fetch('/examples/'+sample.file);
        if(!r.ok) throw Error('Could not load a mini trial sample.');
        return new File([await r.blob()],sample.file,{type:'text/plain'});
      })),
      inputFromURL('enzymes','/examples/enzyme_input.tsv','enzyme_input.tsv'),
      inputFromURL('targets','/examples/targets.tsv','targets.tsv')
    ]);
    const inputs={fragments:await readInput('fragments',fragmentFiles),enzymes,targets};
    checkUploadSize(inputs);
    if(!current()) return;
    if(!state.example) publicInputDraft={files:state.files,errors:state.errors,protocol:structuredClone(state.protocol)};
    state.protocol=structuredClone(initialProtocol);
    state.protocol.pipeline.max_fragments=null;
    state.files=inputs;state.errors={};state.example=true;state.consent=false;state.runMessage='';
    go('workspace');toast('Mini trial loaded: 2 samples × 500 fragments; 2 enzymes and 1 pair.');
  } catch(error) {if(current()) toast(error.message);}
}
function parameterCheck(){const e=protocolErrors();if($('#parameter-message')){$('#parameter-message').textContent=e.length?e.join(' '):'Parameter checks passed.';$('#parameter-message').classList.toggle('success',!e.length);}if($('#yaml-preview'))$('#yaml-preview').value=serializeProtocol();}
function changeWeight(path,text,input){const next=text===''?null:Number(text);setValue('scores.weights.'+path,next);$$('[data-weight]').filter(el=>el.dataset.weight===path&&el!==input).forEach(el=>el.value=next??0);const g=path.split('.')[0],w=weights()[g],sum=Object.values(w).reduce((a,b)=>a+Number(b),0),valid=Object.values(w).every(v=>typeof v==='number'&&v>=0&&v<=1)&&Math.abs(sum-1)<1e-6;const badge=$(`[data-sum="${g}"]`);if(badge){badge.textContent='Σ '+sum.toFixed(2);badge.classList.toggle('invalid',!valid);}parameterCheck();}
async function api(path,options={}){const response=await fetch(path,{...options,headers:{...options.headers,'X-cfREISD-Request':'1',...(state.jobKey&&path.includes('/jobs/')?{'X-Job-Key':state.jobKey}:{})},cache:'no-store',credentials:'omit',redirect:'error',signal:options.signal||AbortSignal.timeout(30000)});if(!response.ok){let message='Request failed (HTTP '+response.status+').';try{message=(await response.json()).error||message;}catch{}const error=new Error(message);error.status=response.status;throw error;}return response;}
async function health({quiet=false}={}){
if(state.assembly==='mm10' && !state.example){
  await checkMouseHealth();
  if(state.assembly==='mm10' && !state.example){
    render('availability');
    if(!quiet)toast(state.mouseHealth==='ready'?'The mm10 service is available.':'The mm10 service is unavailable on this host.');
  }
  return;
}
try{const r=await fetch('/api/health',{cache:'no-store',credentials:'omit',signal:AbortSignal.timeout(15000)}),data=await r.json();state.health=data.status==='ready'?'ready':'unavailable';state.healthMessage=data.message || '';state.retentionHours=data.retention_hours;}catch{state.retentionHours=null;state.health='unavailable';state.healthMessage='The analysis service could not be reached.';}render('availability');if(!quiet)toast(state.health==='ready'?'The analysis service is available.':'Live analysis is not configured or is temporarily unavailable.');}
async function run(){const errors=[];if(issue336())errors.push(issue336());if(!sampleCount())errors.push(state.sampleMode==='upload'?'Choose at least one '+state.assembly+' fragment file.':'Choose an available built-in sample.');for(const f of FILES.filter(f=>state.example||f.key!=='fragments'))if(!state.files[f.key])errors.push('Upload '+f.name+'.');if(!state.example&&state.sampleMode==='registered'&&Number.isInteger(state.cohortLimits.enabled_enzymes)&&summary().enzymes>state.cohortLimits.enabled_enzymes)errors.push(`The analysis server currently allows ${state.cohortLimits.enabled_enzymes} enabled enzymes for this cohort. The operator must apply the unrestricted-screening update before a larger run.`);if(state.sampleMode==='registered'&&Number.isInteger(state.cohortLimits.pairs)&&value('pipeline.run_double',true)&&summary().pairs>state.cohortLimits.pairs)errors.push(`${summary().enzymes} enabled enzymes request ${summary().pairs} pairs. The limit is ${state.cohortLimits.pairs}. Turn off Enzyme pairs for single-enzyme screening, or set Maximum enzyme pairs in Parameters.`);errors.push(...Object.entries(state.errors).filter(([key])=>key!=='fragments'||state.sampleMode==='upload').map(([,message])=>message),...protocolErrors());if(!state.consent)errors.push('Please confirm the data handling terms.');if(errors.length){state.runMessage=errors.join(' ');render();return;}if(activeHealth()!=='ready'){state.runMessage='Live V5 analysis is not available. No job has been submitted. See Methods & contact for the current status.';render();return;}if(state.runBusy)return;state.runBusy=true;state.runMessage='';render();try{const body=new FormData();const mode=state.example?'synthetic':state.sampleMode;
const assembly=state.example?'hg38':state.assembly;
const accession=mode==='builtin'?chosenSample().sample_id:null;
const submittedFragments=state.files.fragments?.files;
body.append('enzymes',state.files.enzymes.files[0],'enzyme_input.tsv');body.append('targets',state.files.targets.files[0],'targets.tsv');body.append('protocol',new Blob([serializeProtocol()],{type:'text/yaml'}),'library_protocol.yaml');body.append('use_example',state.example?'1':'0');if(mode==='registered') body.append('cohort_id',selectedCohort().id);
else if(mode==='builtin' && chosenSample()?.full) body.append('builtin_id',accession);
else if(mode==='builtin') {
  const response=await fetch('/fragment-library/curated/'+encodeURIComponent(accession)+'.bed.gz',{signal:AbortSignal.timeout(15000)});
  if(!response.ok) throw Error('Could not read the selected built-in sample. Please retry.');
  body.append('fragments',await response.blob(),accession+'.bed.gz');
} else {
  for(const file of submittedFragments) body.append('fragments',file,file.name);
}
const j=await(await api((assembly==='mm10'?'/api/mm10':'/api')+'/run',{method:'POST',body})).json();if(!/^[a-f0-9]{20,40}$/.test(j.job_id||'')||!/^[a-f0-9]{64}$/.test(j.job_key||''))throw Error('The server returned an invalid private job link.');state.submittedInputs={
   jobId:j.job_id,assembly,fullSample:body.has('builtin_id')?{sample_id:accession,bed_sha256:chosenSample().bed_sha256,fragment_count:chosenSample().fragment_count}:null,
   enzymes:body.get('enzymes'),targets:body.get('targets'),protocol:body.get('protocol'),
   cohortId:body.get('cohort_id'),mode,accession,fragments:body.getAll('fragments'),synthetic:body.get('use_example')==='1'
 };state.jobAssembly=assembly;state.job=j;state.jobKey=j.job_key;state.coverage=null;state.jobFiles=[];state.jobError='';state.rows=[];state.source='server';state.filter='all';state.search='';location.hash=jobHash();}
catch(e){state.runMessage=e.message;render();}finally{state.runBusy=false;if(state.view==='workspace')render();}}
let activePoll = null;
let retryCount = 0;
function pollJob(){
  clearTimeout(state.pollTimer);
  if(!state.job || !state.jobKey) return;
  const path=jobPath(), key=state.jobKey;
  if(activePoll?.path===path && activePoll.key===key) return activePoll.promise;
  const request={path,key};
  activePoll=request;
  const current=()=>activePoll===request && state.job && jobPath()===path && state.jobKey===key;
  request.promise=(async()=>{
    let next=0;
    try {
      const j=await (await api(path)).json();
      if(!current()) return;
      state.job=j;
      state.jobError='';
      state.jobFiles=(j.files||[]).filter(f=>typeof f==='string'&&!f.startsWith('/')&&!f.split('/').includes('..')&&/\.(tsv|csv|svg|html|zip|json|yaml)$/i.test(f));
      if(j.status==='completed'){
        const rankings=state.jobFiles.filter(f=>/(^|\/)enzyme_ranking\.tsv$/.test(f));
        const file=state.jobFiles.find(f=>f==='combined_ranking.tsv') || state.jobFiles.find(f=>f.endsWith('/combined_ranking.tsv')) ||
          rankings.find(f=>f==='enzyme_ranking.tsv') || (rankings.length===1?rankings[0]:null);
        if(!file) state.jobError='This job completed without a single displayable ranking. Review the output files below.';
        if(file && !state.rows.length){
          const r=await api(outputPath(file));
          const records=parseTSV(await r.text()).rows;
          const rows=records.length?normalizeRows(records):[];
          if(!current()) return;
          state.rows=rows;state.source='server';
          if(!rows.length) state.jobError='The ranking file contains no displayable candidates. Download the output files to inspect this run.';
          if(state.view==='results') render();
        }
        if(state.rows.length && !state.coverage){
          const rows=state.rows;
          const coverage=await Promise.all(coverageMetrics.map(async ([label,name,column])=>{
            if(!state.jobFiles.includes(name)) return [label,null];
            const r=await api(outputPath(name));
            return [label,coverageCounts(parseTSV(await r.text()),column,rows)];
          }));
          if(!current()) return;
          state.coverage=Object.fromEntries(coverage);
        }
      }else if(j.status!=='failed') next=2000;
      retryCount=0;
    }catch(error){
      if(!current()) return;
      const retryable=[408,425,429].includes(error.status)||error.status>=500||
        ['AbortError','TimeoutError','TypeError'].includes(error.name);
      if(retryable){
        if(state.job.status==='loading') state.job.message='Waiting to reconnect to this job…';
        next=Math.min(60000,4000*2**Math.min(retryCount++,4));
        state.jobError='Connection interrupted. Retrying in '+next/1000+' seconds. Your existing job link is saved on this page.';
      }else{
        if(state.job.status==='loading') state.job.message='Unable to retrieve this job.';
        state.jobError=error.status===410?'The server reports that this result has expired. Import a saved ZIP or submit a new analysis.':error.status===404?'This job or output could not be found on this server (404). Check the original job link, or import a saved ZIP.':error.message;
      }
    }finally{
      if(current()){
        activePoll=null;
        if(state.view==='results'){
          if(next) state.pollTimer=setTimeout(pollJob,next);
          const el=$('#progress32');
          if(next && el && !state.jobError && !$('#job32 .form-message')) el.innerHTML=liveJob(state.job);
          else render();
        }
      }
    }
  })();
  return request.promise;
}
function outputPath(file){return jobPath()+'/file/'+file.split('/').map(encodeURIComponent).join('/');}
async function serverDownload(file){try{const r=await api(outputPath(file)),blob=await r.blob();download(file.split('/').at(-1),blob,blob.type);}catch(e){toast(e.message);}}
async function copy(text){try{await navigator.clipboard.writeText(text);toast('Private result link copied. Share only with authorized collaborators.');}catch{toast('Copy was not permitted. Bookmark this result page to save the private link.');}}
function route(){
  const raw=location.hash.slice(1), match=raw.match(/^job=([a-f0-9]{20,40})&key=([a-f0-9]{64})(?:&assembly=(hg38|mm10))?$/);
  if(raw==='example'){preview();window.scrollTo(0,0);return;}
  if(match){
    const assembly=match[3] || (new URLSearchParams(location.search).get('assembly')==='mm10'?'mm10':'hg38');
    if(state.job?.job_id!==match[1] || state.jobKey!==match[2] || state.jobAssembly!==assembly){
      state.job={job_id:match[1],status:'loading',message:'Retrieving private analysis job…'};
      state.coverage=null;state.jobError='';state.search='';state.filter='all';state.rows=[];state.source='server';state.jobFiles=[];
    }
    state.jobKey=match[2];state.jobAssembly=assembly;
    keepJob();retryCount=0;state.view='results';render();pollJob();
  }else{
    const views=['workspace','weights','results','guide','about','privacy'];
    state.view=views.includes(raw)?raw:'workspace';
    clearTimeout(state.pollTimer);
    render();
    if(state.view==='results' && state.job && (state.jobError || !['completed','failed'].includes(state.job.status))) pollJob();
  }
  window.scrollTo(0,0);
}
async function action(name){switch(name){case'larger33':{const n=Number($('[data-size][data-action="larger33"]')?.dataset.size);if([50000,200000].includes(n)){setValue('pipeline.max_fragments',n);state.consent=false;state.runMessage='';go('workspace');}break;}case'sample-builtin':chooseSource('builtin');break;case'sample-upload':chooseSource('upload');break;case'sample-registered':chooseSource('registered');break;case'sample-retry':await loadPanel();break;case'save-inputs':await downloadSubmittedInputs();break;case'reference-mode':await resetReference();break;case'default-enzymes':await loadHumanDefault('enzymes');break;case'default-targets':await loadHumanDefault('targets');break;case'cohorts-refresh':await cohortHealth();break;case'cohort-inputs':await cohortInputs();break;case'menu':$('#nav-switch')?.click();break;case'health':await health();break;case'examples':await examples();break;case'preview':if(location.hash==='#example')await preview();else location.hash='example';break;case'apply-advanced':{const previous=state.protocol;try{state.protocol=mergeProtocol(FALLBACK,jsyaml.load($('#yaml-preview').value));const errors=protocolErrors();if(errors.length)throw Error(errors.join(' '));render();toast('Advanced parameter changes applied.');}catch(e){state.protocol=previous;toast(e.message);}break;}case'export-protocol':{if($('#yaml-preview')&&$('#yaml-preview').value!==serializeProtocol()){toast('Apply the advanced editor changes before exporting.');break;}const e=protocolErrors();if(e.length){toast(e.join(' '));break;}download('library_protocol.yaml',serializeProtocol(),'text/yaml;charset=utf-8');break;}case'reset-parameters':state.protocol=structuredClone(initialProtocol);render();toast('Default parameters restored.');break;case'run':await run();break;case'refresh-job':await pollJob();break;case'copy-job':await copy(privateURL());break;case'download-examples':{const a=document.createElement('a');a.href='/downloads/cfREISD_mini_trial_v1.zip';a.download='cfREISD_mini_trial_v1.zip';a.click();toast('Mini trial bundle: input files, artificial reference and a fixture manifest.');break;}case'export-results':{const cols=[...new Set(state.rows.flatMap(r=>Object.keys(r)))];download(state.source==='example'?'screen-v30.tsv':'combined_ranking.tsv',cols.join('\t')+'\n'+shown().map(r=>cols.map(c=>String(r[c]??'').replace(/[\t\r\n]/g,' ')).join('\t')).join('\n')+'\n','text/tab-separated-values;charset=utf-8');break;}}}
// Navigation is local to the current tab. No browser storage or third-party resources.
function mountNavigation334(){
  const toggle=document.getElementById('nav-switch'), panel=document.getElementById('sidebar');
  if(!toggle||!panel) return;
  const narrow=matchMedia('(max-width: 1023px)');
  let desktop=true, drawer=false;
  function sync(focus=false){
    const mobile=narrow.matches, visible=mobile?drawer:desktop;
    document.body.classList.toggle('compact334',!desktop);
    document.body.classList.toggle('drawer334',mobile&&drawer);
    panel.classList.toggle('open',mobile&&drawer);
    panel.inert=!visible;
    const background=document.querySelector('.main-wrap');
    background.inert=mobile&&drawer;
    for(const entry of document.querySelectorAll('.topbar a,.skip'))entry.inert=mobile&&drawer;
    toggle.setAttribute('aria-expanded',String(visible));
    toggle.title=visible?'Hide navigation':'Show navigation';
    if(focus&&mobile&&drawer)panel.querySelector('a.active, a[aria-current="page"]')?.focus();
    if(!visible&&panel.contains(document.activeElement))toggle.focus();
  }
  function dismiss(returnFocus){
    if(!drawer)return;
    drawer=false;sync();if(returnFocus)toggle.focus();
  }
  toggle.addEventListener('click',()=>{if(narrow.matches)drawer=!drawer;else desktop=!desktop;sync(true)});
  document.querySelector('.shade334').addEventListener('click',()=>dismiss(true));
  panel.addEventListener('click',e=>{if(e.target.closest('a'))dismiss(true)});
  document.addEventListener('keydown',e=>{
    if(!drawer)return;
    if(e.key==='Escape'){e.preventDefault();dismiss(true);return}
    if(e.key==='Tab'){
      const visible=[toggle,...Array.from(panel.querySelectorAll('a,button,summary')).filter(el=>el.getClientRects().length&&!el.disabled)];
      if(e.shiftKey&&document.activeElement===toggle){e.preventDefault();visible.at(-1).focus()}
      else if(!e.shiftKey&&document.activeElement===visible.at(-1)){e.preventDefault();toggle.focus()}
    }
  });
  window.addEventListener('hashchange',()=>dismiss(false));
  narrow.addEventListener('change',()=>{drawer=false;sync()});
  sync();
}
mountNavigation334();
// Display extra guidance only where text or tables need the space.
function watchWidths334(){
 const host=document.querySelector('#main');
 if(!host||!window.ResizeObserver)return;
 let frame=0;
 const measure=()=>{
  frame=0;
  for(const hint of host.querySelectorAll('.scrollhint334')){
   const target=hint.nextElementSibling,more=target&&target.scrollWidth>target.clientWidth+1;
   hint.hidden=!more;
   hint.classList.toggle('needs334',!!more);
  }
  const label=host.querySelector('.selection334'),select=host.querySelector('#panel-sample');
  if(!label||!select)return;
  const probe=document.createElement('span');
  const css=getComputedStyle(select);
  probe.style.cssText='position:fixed;visibility:hidden;left:0;top:0;width:max-content;white-space:nowrap;pointer-events:none';
  probe.style.font=css.font;
  probe.textContent=label.textContent;
  document.body.append(probe);
  const clipped=probe.offsetWidth+parseFloat(css.paddingLeft)+parseFloat(css.paddingRight)+14>select.clientWidth;
  probe.remove();
  label.hidden=!clipped;
  label.classList.toggle('needs334',clipped);
 };
 const request=()=>{if(!frame)frame=requestAnimationFrame(measure)};
 new ResizeObserver(request).observe(host);
 new MutationObserver(request).observe(host,{childList:true,subtree:true});
 window.addEventListener('resize',request);
 request();
}
watchWidths334();

document.addEventListener('click',async e=>{
const tab=e.target.closest('[data-tabjob]');
if(tab){const job=tabJobs.get(tab.dataset.tabjob);if(job)location.hash=job.hash;return;}
const a=e.target.closest('[data-action]');if(a){e.preventDefault();await action(a.dataset.action);return;}const remove=e.target.closest('[data-remove]');if(remove){state.consent=false;state.runMessage='';++inputRevisions[remove.dataset.remove];delete state.files[remove.dataset.remove];delete state.errors[remove.dataset.remove];render();return;}const f=e.target.closest('[data-filter]');if(f){state.filter=f.dataset.filter;updateResults();return;}const file=e.target.closest('[data-server-file]');if(file)await serverDownload(file.dataset.serverFile);});
document.addEventListener('keydown',e=>{if((e.key==='Enter'||e.key===' ')&&e.target.matches('label[role="button"]')){e.preventDefault();document.getElementById(e.target.htmlFor)?.click();}});
document.addEventListener('input',e=>{const t=e.target;if(t.dataset.weight)changeWeight(t.dataset.weight,t.value,t);else if(t.dataset.param){setValue(t.dataset.param,t.value===''?null:Number(t.value));parameterCheck();}else if(t.id==='result-search'){state.search=t.value;updateResults();}});
document.addEventListener('change',async e=>{const t=e.target;if(t.id==='cap32'){
  if(t.value==='custom'){
    go('weights');
    setTimeout(()=>document.getElementById('p-pipeline.max_fragments')?.select(),100);
    return;
  }
  setValue('pipeline.max_fragments',t.value==='all'?null:Number(t.value));
  setValue('pipeline.sampling_mode','uniform');
  state.consent=false;state.runMessage='';render();return;
}
if(t.id==='sample-species'){await chooseAssembly(t.value);return;}
if(t.id==='panel-sample'){if(state.runBusy||!assemblySamples().some(r=>r.sample_id===t.value))return;state.accession=t.value;lastSample[state.assembly]=t.value;state.consent=false;state.runMessage='';render('sample');return;}if(t.id==='condition'){state.condition=t.value;resetReference();return;}if(t.dataset.file){await takeFiles(t.dataset.file,t.files);return;}if(t.id==='data-consent'){state.consent=t.checked;return;}if(t.dataset.mode){state.consent=false;state.runMessage='';setValue('pipeline.run_'+t.dataset.mode,t.checked);render();return;}if(t.dataset.bool){setValue(t.dataset.bool,t.checked);parameterCheck();return;}if(t.dataset.select){setValue(t.dataset.select,t.value);if(state.view==='workspace'){state.consent=false;$('#data-consent').checked=false;}else parameterCheck();return;}if(t.id==='import-results'&&t.files[0]){try{const result=await readResultsFile(t.files[0]);state.rows=result.rows;state.source='import';state.coverage=result.coverage;state.filter='all';state.search='';clearTimeout(state.pollTimer);state.job=null;state.jobKey='';state.jobFiles=[];go('results');toast('Ranking imported locally. No upload was performed.');}catch(e){toast(e.message);}}});
document.addEventListener('dragover',e=>{const c=e.target.closest('[data-drop]');if(c){e.preventDefault();c.classList.add('drag');}});document.addEventListener('dragleave',e=>{const c=e.target.closest('[data-drop]');if(c&&!c.contains(e.relatedTarget))c.classList.remove('drag');});document.addEventListener('drop',async e=>{const c=e.target.closest('[data-drop]');if(c){e.preventDefault();await takeFiles(c.dataset.drop,e.dataTransfer.files);}});
window.addEventListener('hashchange',route);
(async()=>{try{const r=await fetch('/downloads/library_protocol.template.yaml');if(r.ok){const p=jsyaml.load(await r.text());state.protocol={...structuredClone(FALLBACK),...p,scores:{...FALLBACK.scores,...p.scores,weights:structuredClone(DEFAULT)}};state.protocol.pipeline.max_fragments=10000;state.protocol.pipeline.sampling_mode='uniform';initialProtocol=structuredClone(state.protocol);}}catch{}route();health({quiet:true});cohortHealth();loadPanel();fillHumanDefaults();})();
