#!/usr/bin/env python3
"""One entry point for the current paper. Run from any working directory."""
from pathlib import Path
import argparse,csv,hashlib,importlib.util,json,os,shutil,subprocess,sys,time

ROOT=Path(__file__).resolve().parent
def run(command):
    print('Running:', ' '.join(map(str,command)),flush=True)
    if str(command[0])=='Rscript':
        folder=ROOT/'output/logs';folder.mkdir(parents=True,exist_ok=True)
        log=folder/(str(command[2])+'.log')
        with log.open('w') as handle:
            result=subprocess.run(list(map(str,command)),cwd=ROOT,stdout=handle,stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit('\n'.join(log.read_text().splitlines()[-25:])+'\nFull log: '+str(log))
        print('Numerical run completed. Log:',log,flush=True)
    else:subprocess.run(list(map(str,command)),cwd=ROOT,check=True)
def verify():
    manifest=ROOT/'MANIFEST.csv'
    if manifest.exists():
        with manifest.open() as f:
            for row in csv.DictReader(f):
                p=ROOT/row['path']
                if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=row['sha256']:
                    raise SystemExit('Missing or modified package input: '+row['path'])
    else:raise SystemExit('MANIFEST.csv is missing; obtain a complete release.')
    assert hashlib.md5((ROOT/'estimates/retained/fit.rds').read_bytes()).hexdigest()=='bcefbc9ed535067dd46807950fabafb2'
    print('Package input checksums verified.',flush=True)
def expected_assets():
    audit=json.loads((ROOT/'reference/paper_inventory.json').read_text())
    return sorted({asset['path'] for item in audit['inventory'] for asset in item['assets']})
def outputs():
    for folder in ['Figures_JEDC','Tables']:(ROOT/'output'/folder).mkdir(parents=True,exist_ok=True)
    for p in (ROOT/'paper/Tables').glob('*.tex'):(ROOT/'output/Tables'/p.name).unlink(missing_ok=True)
    for name in ['draw_paper_grayscale','build_covariance_evaluation_tables','build_kanzig_lp_table',
                 'build_piffer_lp_assets','build_retained_moment_comparison']:
        run([sys.executable,ROOT/'code/python'/(name+'.py')])
    expected=expected_assets()
    for p in (ROOT/'output/Figures_JEDC').glob('*.pdf'):
        if 'Figures_JEDC/'+p.name not in expected:p.unlink()
    missing=[s for s in expected if not (ROOT/'output'/s).is_file()]
    if missing:raise SystemExit('Missing paper figures: '+', '.join(missing))
    changed=[]
    for p in (ROOT/'paper/Tables').glob('*.tex'):
        if p.read_bytes()!=(ROOT/'output/Tables'/p.name).read_bytes():changed.append(p.name)
    if changed:raise SystemExit('Numerical tables differ from the paper: '+', '.join(changed))
    report={'figures':len(expected),'tables':len(list((ROOT/'paper/Tables').glob('*.tex'))),
     'all_table_sources_match_paper':True,'fit_md5':'bcefbc9ed535067dd46807950fabafb2'}
    (ROOT/'output/reproduction_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(f"Reproduced {report['figures']} paper figures and {report['tables']} table sources.",flush=True)
def paper():
    for binary in ['pdflatex','bibtex']:
        if not shutil.which(binary):raise SystemExit(binary+' is required for --paper.')
    dest=ROOT/'output/paper';dest.mkdir(exist_ok=True)
    env=os.environ.copy();env['TEXINPUTS']=os.pathsep.join(map(str,[dest,ROOT/'output',ROOT/'paper']))+os.pathsep
    env['BIBINPUTS']=str(ROOT/'paper')+os.pathsep
    names=['main_Dec2026_JEDC','main_Dec2026_OnlineAppendix_JEDC']
    def latex(name):
        p=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',f'-output-directory={dest}',name+'.tex'],cwd=ROOT/'paper',env=env,capture_output=True,text=True)
        (dest/(name+'.stdout.txt')).write_text(p.stdout+p.stderr)
        if p.returncode:raise SystemExit((p.stdout+p.stderr)[-3000:])
    for name in names:
        latex(name)
        subprocess.run(['bibtex',name],cwd=dest,env=env,check=True,stdout=subprocess.DEVNULL)
    for _ in range(3):
        for name in names:latex(name)
    for name in names:
        log=(dest/(name+'.log')).read_text(errors='replace')
        if any(s in log for s in ('There were undefined references','There were undefined citations','Rerun to get cross-references right')):
            raise SystemExit('Unresolved LaTeX references in '+name+'.log')
    print('Both documents compiled in output/paper.',flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--diagnostics',action='store_true',help='recompute and check the supplementary results in Online Appendices G, H and J')
    parser.add_argument('--variants',action='store_true',help='check the two alternative fits and their percentile errors at 5Q-8Q')
    parser.add_argument('--check',action='store_true',help='verify package completeness only (no external dependencies)')
    parser.add_argument('--recompute',action='store_true',help='replay filtering, densities, joint-risk simulation, LPs and covariance scoring at saved estimates')
    parser.add_argument('--inference',action='store_true',help='recompute conditional standard errors at the saved estimate')
    parser.add_argument('--estimate',action='store_true',help='resume parameter estimation in output/estimate; leaves the published estimate unchanged')
    parser.add_argument('--seconds',type=int,default=600,help='optimization budget for --estimate')
    parser.add_argument('--paper',action='store_true',help='compile the paper and Online Appendix after generating outputs')
    args=parser.parse_args();start=time.monotonic();verify()
    if args.check:return
    if not (args.inference or args.estimate):
        if any(importlib.util.find_spec(p) is None for p in ['numpy','matplotlib']):
            raise SystemExit('Install dependencies first: python3 -m pip install -r requirements.txt')
    if args.seconds<=0:parser.error('--seconds must be positive')
    if args.diagnostics:
        if not shutil.which('Rscript'):raise SystemExit('Rscript is required for --diagnostics.')
        run([sys.executable,ROOT/'code/python/replay_diagnostics.py'])
    if args.variants:
        run(['Rscript',ROOT/'code/check_variants.R','variants'])
    if args.recompute or args.inference or args.estimate:
        if not shutil.which('Rscript'):raise SystemExit('Rscript is required for numerical replay.')
        mode='estimate' if args.estimate else 'inference' if args.inference else 'recompute'
        run(['Rscript',ROOT/'code/run_numerics.R',mode,args.seconds])
        if args.estimate or args.inference:
            verify()
            return
    outputs()
    if args.paper:paper()
    verify()
    print(f'Completed in {time.monotonic()-start:.1f} seconds. Outputs: {ROOT / "output"}',flush=True)
if __name__=='__main__':main()
