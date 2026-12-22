import assert from 'node:assert/strict';
import fs from 'node:fs';
import vm from 'node:vm';

const publicDir = new URL('../public/',import.meta.url);
const read = path => fs.readFileSync(new URL(path,publicDir), 'utf8');
const app = read('assets/app.js').split("document.addEventListener('click'")[0];
function newTab() {
  const ctx = vm.createContext({structuredClone, File, Response, AbortSignal, console,
    fetch: async path => new Response(read(path.substring(1))),
    location:{hash:'#workspace'}, document:{}, window:{}});
  vm.runInContext(read('assets/js-yaml.min.js'),ctx);
  vm.runInContext(app,ctx);
  const run = expression => vm.runInContext(expression,ctx);
  run('render=()=>{}; toast=()=>{}');
  return {ctx,run};
}

const a=newTab(), b=newTab();
await Promise.all([a.run('fillHumanDefaults()'), b.run('fillHumanDefaults()')]);
for (const tab of [a,b]) {
  assert.equal(tab.run('summary().enzymes'),19);
  assert.equal(tab.run('summary().pairs'),171);
  assert.equal(tab.run('state.files.targets.parsed.rows.length'),248);
  for (const key of ['enzymes','targets']) {
    const name=tab.run(`state.files.${key}.files[0].name`);
    assert.equal(await tab.run(`state.files.${key}.files[0].text()`),read('examples/'+name));
    assert.ok(tab.run(`defaultLink('${key}')`).includes('download="'+name+'"'));
  }
}
a.run('state.protocol.scores.weights.final={global_cpg:1,target_cpg:0,roi:0}');
const aProtocol=a.run('serializeProtocol()');
assert.notEqual(b.run('serializeProtocol()'),aProtocol);
const target=a.run('state.files.targets');
const userEnzyme="enzyme_name\trecognition_sequence\tenabled\nMspI\tC^CGG\tTRUE\n";
a.ctx.userEnzyme=userEnzyme;
const useOwn=()=>a.run("takeFiles('enzymes',[new File([userEnzyme],'own.tsv')])");
await useOwn();
assert.equal(a.run('state.files.targets'),target);
await a.run('examples()');
assert.equal(a.run("state.example"),true);
assert.equal(a.run('summary().enzymes'),2);
assert.equal(a.run('summary().pairs'),1);
assert.ok(a.run("defaultLink('enzymes',true)").includes('download="enzyme_input.tsv"'));
assert.equal(a.run("state.files.targets.files[0].name"),'targets.tsv');
assert.match(a.run("defaultLink('targets',true)"),/href="\/examples\/targets.tsv"/);
await a.run('resetReference()');
assert.equal(a.run("state.files.enzymes.files[0].name"),'own.tsv');
assert.equal(a.run('state.files.targets'),target);
const original=a.ctx.fetch;
let resume;
a.ctx.fetch=path=>new Promise(resolve=>{resume=()=>resolve(original(path));});
const late=a.run("loadHumanDefault('enzymes')");
await useOwn();
resume();await late;
assert.equal(a.run("state.files.enzymes.files[0].name"),'own.tsv');
a.ctx.fetch=original;
await a.run("loadHumanDefault('enzymes')");
assert.equal(a.run("state.files.enzymes.isDefault"),true);
assert.equal(a.run('state.files.targets'),target);
assert.equal(a.run("serializeProtocol()"),aProtocol);
assert.equal(b.run('weights().final.global_cpg'),0.3);
console.log('PASS: downloadable bytes, human/synthetic separation, single-file replacement and restore, pending requests, tab-specific weights.');
