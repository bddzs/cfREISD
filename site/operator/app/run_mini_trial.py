#!/usr/bin/env python3
"""Run the actual installed V5 engine on a tiny synthetic fixture."""
from __future__ import annotations
import argparse,csv,hashlib,json,math,os,shutil,subprocess,sys,tempfile,time
from pathlib import Path
from fragment_io import prepare_indexed_bed
BASE=Path(__file__).resolve().parent.parent

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--output',type=Path)
 args=parser.parse_args()
 output=(args.output or BASE/'trial_results'/time.strftime('mini_%Y%m%d_%H%M%S')).resolve()
 output.mkdir(parents=True,exist_ok=False)
 report={'status':'failed','scientific_validation':False,'real_V5_execution':False,'output':str(output)}
 try:
  import pysam,yaml
  if not (BASE/'engine/modules/scoring_v5.py').is_file():raise RuntimeError('V5 source is not installed. Run install.sh with the existing engine path first.')
  reference=BASE/'reference/synthetic.fa'
  if not Path(str(reference)+'.fai').exists():pysam.faidx(str(reference))
  manifest=json.loads((BASE/'examples/mini_manifest.json').read_text())
  for name,digest in manifest['sha256'].items():
   if hashlib.sha256((BASE/'examples'/name).read_bytes()).hexdigest()!=digest:raise RuntimeError('Mini trial checksum mismatch: '+name)
  inp=output/'input';inp.mkdir()
  samples=[]
  for i,sample in enumerate(manifest['samples'],1):
   original=BASE/'examples'/sample['file'];dest=inp/f'mini_{i:03d}.bed'
   rows=list(csv.DictReader(original.open(),delimiter='\t'))
   if len(rows)!=sample['fragments']:raise RuntimeError('Unexpected sample row count.')
   with dest.open('w') as handle:
    for r in rows:handle.write('\t'.join(r[k] for k in ['chrom','start','end'])+'\n')
   indexed=prepare_indexed_bed(dest)
   samples.append({'sample_id':f'MINI_{i:03d}','fragment_file':str(indexed)})
  with (inp/'samples.tsv').open('w') as handle:
   writer=csv.DictWriter(handle,fieldnames=['sample_id','fragment_file'],delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(samples)
  for name in ['enzyme_input.tsv','targets.tsv','library_protocol.yaml']:shutil.copy2(BASE/'examples'/name,inp/name)
  p=yaml.safe_load((inp/'library_protocol.yaml').read_text());p.setdefault('pipeline',{}).update({'run_single':True,'run_double':True,'max_fragments':None,'max_double_enzymes':None,'max_double_pairs':None});(inp/'library_protocol.yaml').write_text(yaml.safe_dump(p,sort_keys=False))
  report['indexed_fragment_files']=[{'file':r['fragment_file'],'tbi_exists':Path(r['fragment_file']+'.tbi').is_file()} for r in samples]
  results=output/'results';env={**os.environ,'CFREISD_ALLOWED_FRAGMENT_ROOTS':str(inp)}
  before=time.monotonic();log=output/'trial.log'
  with log.open('w') as handle:
   process=subprocess.run([sys.executable,str(BASE/'app/run_pipeline.py'),'--input-dir',str(inp),'--results-dir',str(results),'--reference',str(reference)],stdout=handle,stderr=subprocess.STDOUT,env=env,timeout=600)
  report.update({'engine_exit_code':process.returncode,'elapsed_seconds':round(time.monotonic()-before,3),'real_V5_execution':True})
  if process.returncode:raise RuntimeError('The actual V5 process failed. Inspect trial.log; do not treat the illustrative website scores as expected results.')
  required=['enzyme_ranking.tsv','double_enzyme_final.tsv','combined_ranking.tsv','BS_results.tsv','TES_CpG_results.tsv','TES_ROI_results.tsv','valid_fragments.tsv','double_valid_fragments.tsv','report.html','results_bundle.zip']
  missing=[name for name in required if not (results/name).is_file()]
  if missing:raise RuntimeError('Missing outputs: '+', '.join(missing))
  rows=list(csv.DictReader((results/'combined_ranking.tsv').open(),delimiter='\t'))
  scores=[float(r['FINAL_SCORE']) for r in rows]
  if len(rows)!=3 or not all(math.isfinite(x) and 0<=x<=100 for x in scores) or scores!=sorted(scores,reverse=True):raise RuntimeError('Expected 3 sorted candidates with finite 0–100 scores.')
  counts={mode:sum(r.get('mode','').upper()==mode for r in rows) for mode in ['SINGLE','DOUBLE']}
  if counts!={'SINGLE':2,'DOUBLE':1}:raise RuntimeError('Expected 2 single and 1 paired candidates.')
  def valid_count(path):
   count=0
   for r in csv.DictReader(path.open(),delimiter='\t'):
    if int(r['length'])!=int(r['end'])-int(r['start']) or not 100<=int(r['length'])<=250:raise RuntimeError('Invalid selected-fragment length.')
    count+=1
   return count
  valid_single=valid_count(results/'valid_fragments.tsv');valid_double=valid_count(results/'double_valid_fragments.tsv')
  if not valid_single or not valid_double:raise RuntimeError('Fixture did not yield non-empty single and paired outputs. Check cut/strand and fragment-reader compatibility.')
  report.update({'status':'passed','sample_count':2,'input_fragments':1000,'single_candidates':2,'pair_candidates':1,'valid_single_rows':valid_single,'valid_double_rows':valid_double,'top_candidate':rows[0]['enzyme'],'top_final_score':scores[0],'note':'Workflow smoke test only; this does not establish scientific or experimental validity.'})
 except Exception as exc:
  report['error']=str(exc)
  log_path=output/'trial.log'
  if log_path.exists():report['log_tail']=log_path.read_text(errors='replace').splitlines()[-60:]
 (output/'trial_summary.json').write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps(report,indent=2));return 0 if report['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
