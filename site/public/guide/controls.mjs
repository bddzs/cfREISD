const controls = {hg38:[37,29,2,1,29401360,27949,20084], mm10:[8,6,1,1,21867550,16009,21846]};
const button = document.getElementById('verify'), status = document.getElementById('status');
const show = lines => {status.textContent = lines.join('\n')};
async function check(assembly) {
  const name = 'cfREISD_mini_' + assembly + '.cov.gz';
  const response = await fetch('/validation/' + name, {cache:'no-cache',signal:AbortSignal.timeout(45000)});
  if (!response.ok) throw Error('Test file unavailable (' + response.status + ').');
  const file = new File([await response.blob()],name);
  const worker = new Worker('/validation/worker.mjs',{type:'module'});
  let timer;
  try {
    const r = await new Promise((resolve,reject)=>{
      timer = setTimeout(()=>reject(Error('Reference loading timed out. Retry the check.')),120000);
      worker.onerror = () => reject(Error('Cannot load the coverage worker.'));
      worker.onmessage = ({data}) => {
        if (data.error) reject(Error(data.error));
        else if (data.result) resolve(data.result);
      };
      worker.postMessage({file,assembly,depth:5,minSites:3});
    });
    const measured=[r.matched,r.hit.dyads,r.hit.islands,r.hit.promoters,r.den.dyads,r.den.islands,r.den.promoters];
    if (r.assembly!==assembly || r.depth!==5 || r.minSites!==3 || r.rows!==r.matched || r.offRef!==0 || r.noncanonical!==0 ||
        measured.some((n,i)=>n!==controls[assembly][i])) throw Error('Unexpected counts or exclusions. Observed values '+measured.join(' / '));
    return 'PASS · '+assembly+' · '+measured[0]+' matching rows · '+measured.slice(1,4).join(' / ')+' covered · 0 excluded';
  } finally { clearTimeout(timer); worker.terminate(); }
}
button.disabled=false;
show(['Ready to check the browser, coverage worker and reference files.']);
button.onclick=async()=>{
  button.disabled=true;
  status.removeAttribute('data-failed');
  const lines=[];
  try {
    for(const assembly of Object.keys(controls)){
      show([...lines,'Checking '+assembly+'…']);
      try{lines.push(await check(assembly));}
      catch(e){lines.push('CHECK FAILED · '+assembly+' · '+e.message);status.setAttribute('data-failed','');}
    }
    show(lines);
  }finally{button.disabled=false;}
};
