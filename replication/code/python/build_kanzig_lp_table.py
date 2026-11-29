"""Build the GDP robustness table from frozen estimates, without reestimation."""
from pathlib import Path
import csv
import hashlib
import json

root = Path(__file__).resolve().parents[2]
revision = root / 'output'
source = root / 'estimates/oil_news'
def read(name):
    with (source / name).open() as f:
        return list(csv.DictReader(f))
main = read('lp_responses_68_90.csv')
robust = read('robustness_responses_68_90.csv')
def pick(rows, horizon, lead, **criteria):
    found = [r for r in rows if r['variable']=='real_output' and
             int(r['horizon'])==horizon and int(r['lp_lead'])==lead and
             all(r[k]==v for k,v in criteria.items())]
    assert len(found)==1, (horizon,lead,criteria)
    return found[0]
def cell(r):
    return f"{float(r['estimate']):.3f} [{float(r['lower90']):.3f}, {float(r['upper90']):.3f}]"
lines = [r'\begin{table}[p]',r'\centering',
 r'\caption{\JEDCrev{Initial GDP asymmetry responses: robustness checks}}',
 r'\label{tab:kanzig_lp_checks}',r'\begingroup\small\ifJEDCchanges\color{red}\fi',
 r'\setlength{\tabcolsep}{4pt}',r'\begin{tabular}{llcc}',r'\hline',
 r'Projection sample / timing & Maturity & Lead 0 & Lead 1 \\',r'\hline',
 r'\multicolumn{4}{l}{\textit{Panel A: Third cumulant (percentage points cubed)}} \\']
for label, rows, criteria in [
    ('Baseline',main,dict(timing='deadline',cumulant='3')),
    ('Pre-Covid',robust,dict(sample='pre_covid',outcome='cumulant_3')),
    ('Cutoffs 14 days earlier',main,dict(timing='deadline_minus_14days',cumulant='3'))]:
    for h in (4,8):
        lines.append(f'{label} & {h//4} year'+('s' if h==8 else '')+' & '+
                     ' & '.join(cell(pick(rows,h,l,**criteria)) for l in (0,1))+r' \\')
lines.extend([r'\hline',r'\multicolumn{4}{l}{\textit{Panel B: Standardized skewness (dimensionless)}} \\'])
for label,sample in [('Baseline','full'),('Pre-Covid','pre_covid')]:
    for h in (4,8):
        lines.append(f'{label} & {h//4} year'+('s' if h==8 else '')+' & '+
            ' & '.join(cell(pick(robust,h,l,sample=sample,outcome='standardized_skewness')) for l in (0,1))+r' \\')
lines.extend([r'\hline',r'\end{tabular}',r'\endgroup',r'\par\medskip',
 r'\begin{minipage}{\textwidth}\footnotesize',
 r'\JEDCrev{Estimates with pointwise 90\% confidence intervals in brackets; all figures display both 68\% and 90\% bands. Lead zero is the first exposed survey. Baseline and earlier-cutoff projections use 125 origins, 1991Q4--2023Q4; pre-Covid projections use 101 origins, 1991Q4--2017Q4, with all response dates before 2020. The pre-Covid regressions use the baseline surprise scale; the earlier-cutoff exposure uses its own standard deviation. All retain the same full-sample affine-model parameters. Calendar HAC8 standard errors and Student-$t$ critical values are conditional on reconstructed outcomes.}',
 r'\end{minipage}',r'\end{table}'])
(revision/'Tables/kanzig_lp_robustness.tex').write_text('\n'.join(lines)+'\n')
inputs = ['lp_responses_68_90.csv','robustness_responses_68_90.csv','numerical_checks.csv']
manifest = {'experiment':str(source),'estimation_rerun':False,
 'inputs':{n:hashlib.sha256((source/n).read_bytes()).hexdigest() for n in inputs},
 'confidence_levels':[0.68,0.90], 'bands':'pointwise, conditional on reconstructed cumulants',
 'scripts':['code/python/export_kanzig_lp_figures.R',
            'code/python/build_kanzig_lp_table.py']}
(revision/'Tables/kanzig_lp_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('GDP robustness table and provenance written.')
