const msg = document.querySelector('#panel-status');
const table = document.querySelector('#panel-table');
async function load(path) {
  const response = await fetch(path,{cache:'no-store',credentials:'omit',signal:AbortSignal.timeout(20000)});
  if (!response.ok) throw Error('Catalog unavailable');
  return response.json();
}
try {
  const [labels,live] = await Promise.all([load('/fragment-library/curated/catalog.json'),load('/api/builtin-samples')]);
  if (!Array.isArray(labels) || !Array.isArray(live.samples) || live.scope!=='full' || !labels.length) throw Error();
  const byId = new Map(labels.map(r=>[r.sample_id,r]));
  const rows = live.samples;
  if (byId.size!==labels.length || rows.length!==byId.size || new Set(rows.map(r=>r.sample_id)).size!==byId.size) throw Error();
  const total = {hg38:0,mm10:0};
  const body = document.createDocumentFragment();
  for (const r of rows) {
    const m = byId.get(r.sample_id);
    if (!m || m.assembly!==r.assembly || !Object.hasOwn(total,r.assembly) ||
        !Number.isSafeInteger(r.fragment_count) || r.fragment_count<1 || !/^[a-f0-9]{64}$/.test(r.bed_sha256)) throw Error();
    total[r.assembly]++;
    const tr = document.createElement('tr');
    for (const field of [m.label,r.assembly,r.sample_id,m.source,r.fragment_count.toLocaleString('en-US')]) {
      const td=document.createElement('td');
      td.textContent=field;
      tr.append(td);
    }
    body.append(tr);
  }
  table.tBodies[0].replaceChildren(body);
  table.hidden=false;
  msg.textContent=rows.length+' libraries · '+total.hg38+' human (hg38) · '+total.mm10+' mouse host (mm10)';
} catch {
  msg.textContent='The full catalogue is unavailable or disagrees with the sample definitions. Reload the page or use Upload my samples. Small workflow examples are listed separately below.';
}
