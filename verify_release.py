"""Check this distribution and optionally reproduce its synthetic example locally."""
from pathlib import Path, PurePosixPath
import argparse, csv, hashlib, json, math, os, re, subprocess, sys, tempfile, zipfile
ROOT=Path(__file__).resolve().parent

def require(ok, reason):
    if not ok:
        raise SystemExit('CHECK: '+reason)

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def check_tree():
    tracked=set()
    for row in (ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines():
        s,sep,n=row.partition('  ')
        require(sep and re.fullmatch('[a-f0-9]{64}',s) and re.fullmatch('[a-zA-Z0-9_./-]+',n) and not n.startswith('/') and '..' not in PurePosixPath(n).parts and n not in tracked,'invalid manifest')
        f=ROOT/n
        require(f.is_file() and not f.is_symlink() and f.resolve().is_relative_to(ROOT) and digest(f)==s,'file mismatch '+n)
        tracked.add(n)
    require(len(tracked)==148 and 'verify_release.py' in tracked,'manifest size')
    print('PASS: %d files match the source manifest.'%len(tracked), flush=True)
    pub=ROOT/'site/public/examples'
    catalog=rows(ROOT/'enzyme_catalog_review.tsv')
    names=[r['name'] for r in catalog if r['role'] in ('default','optional')]
    defaults=[r['name'] for r in catalog if r['role']=='default']
    require(len(names)==len(set(names))==40 and len(defaults)==19 and 'DraI' not in names,'enzyme catalogue')
    for r in catalog:
        k=int(r['cut_after_bases'])
        seq=r['sequence_5to3']
        require(0<=k<=len(seq) and r['V5_notation']==seq[:k]+'^'+seq[k:],'cut notation')
    current=[[r['name'],r['V5_notation']] for r in catalog if r['role']!='form_template_only']
    js=(ROOT/'site/public/assets/app.js').read_text('utf-8')
    require(json.loads(js.split('const catalog336 = ',1)[1].split(';',1)[0])==current,'catalogue in app.js')
    require([[r['enzyme_name'],r['recognition_sequence']] for r in rows(pub/'common_enzymes.tsv')]==current[:19],'default TSV')
    print('PASS: 40 enzyme entries, 19 defaults and consistent cut notation.')
    op=ROOT/'site/operator'
    manifest=json.loads((pub/'mini_manifest.json').read_text('utf-8'))
    require(manifest['synthetic'] and not manifest['contains_human_data'],'wrong fixture')
    require(digest(pub/'mini_manifest.json')==digest(op/'examples/mini_manifest.json'),'manifest copies')
    old=json.loads((pub/'screen-v30.json').read_text('utf-8'))
    for n,s in manifest['sha256'].items():
        require(digest(pub/n)==digest(op/'examples'/n)==s,'input '+n)
    require(digest(pub/'screen-v30.tsv')==digest(ROOT/'example-ranking.tsv')==old['sha256']['screen-v30.tsv'],'reference output')
    require(digest(op/'reference/synthetic.fa')==old['sha256']['synthetic.fa'],'synthetic reference')
    bundle=pub/'screen-v30-results.zip'
    require(digest(bundle)==old['sha256'][bundle.name],'historical example')
    with zipfile.ZipFile(bundle) as z:
        require(z.testzip() is None and z.read('combined_ranking.tsv')==(ROOT/'example-ranking.tsv').read_bytes(),'demo ranking')
    with zipfile.ZipFile(ROOT/'site/public/downloads/cfREISD_mini_trial_v1.zip') as z:
        require(z.testzip() is None and len(z.namelist())==8,'trial bundle')
        for n in [*manifest['sha256'],'mini_manifest.json','MINI_TRIAL_README.txt','synthetic.fa']:
            f=op/('reference' if n=='synthetic.fa' else 'examples')/n
            require(z.read('cfREISD_mini_trial_v1/'+n)==f.read_bytes(),'trial member '+n)
    print('PASS: synthetic inputs, packaged web example and expected ranking agree.',flush=True)

def reproduce():
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
    with tempfile.TemporaryDirectory(prefix='cfreisd_trial_') as dest:
        out=Path(dest)/'test'
        p=subprocess.run([sys.executable,'-B',str(ROOT/'site/operator/app/run_mini_trial.py'),'--output',str(out)],cwd=ROOT,env=env,capture_output=True,timeout=690)
        if p.returncode:
            print('Check the pinned dependencies and Python version. Trial process returned',p.returncode,file=sys.stderr)
            raise SystemExit(1)
        summary=json.loads((out/'trial_summary.json').read_text('utf-8'))
        require(summary['status']=='passed' and summary['input_fragments']==1000 and summary['real_V5_execution'] is True,'synthetic trial')
        actual=rows(out/'results/combined_ranking.tsv')
        expected=rows(ROOT/'example-ranking.tsv')
        require(len(actual)==len(expected)==3,'number of candidates')
        for result,ref in zip(actual,expected):
            require(result.keys()==ref.keys(),'ranking columns')
            for key,v in ref.items():
                u=result[key]
                if key in ('rank','enzyme','mode','fragment_number'):
                    ok=(u==v)
                else:
                    ok=math.isfinite(float(u)) and math.isclose(float(u),float(v),rel_tol=1e-8,abs_tol=1e-9)
                require(ok,'rank '+ref['rank']+' '+key)
        refhits=rows(ROOT/'site/public/examples/coverage-v33.tsv')
        require(len(refhits)==3,'reference coverage rows')
        for kind in ('CpG','ROI'):
            coverage=rows(out/f'results/TES_{kind}_results.tsv')
            require(len(coverage)==3,'coverage row count')
            for ref in refhits:
                same=[r for r in coverage if (r['mode'],r['enzyme'])==(ref['mode'],ref['enzyme'])]
                require(len(same)==1 and all(same[0][kind+s]==ref[kind+s] for s in ['_hits','_total']),kind+' counts for '+ref['enzyme'])
        with zipfile.ZipFile(out/'results/results_bundle.zip') as z:
            require(z.testzip() is None and z.read('combined_ranking.tsv')==(out/'results/combined_ranking.tsv').read_bytes(),'result bundle')
        for r in actual:
            print('%s   %s products   %.2f points'%(r['enzyme'],r['fragment_number'],float(r['FINAL_SCORE'])))
        print('PASS: all three rankings, score columns, CpG counts, merged-region counts and result ZIP. Synthetic test only.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trial',action='store_true',help='also run V5 locally on the two synthetic input tables')
    args=ap.parse_args()
    check_tree()
    if args.trial:
        reproduce()
