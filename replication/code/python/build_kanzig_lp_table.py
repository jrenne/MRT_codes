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
    digits = 3 if r.get("outcome") == "standardized_skewness" else 2
    return f"{float(r['estimate']):.{digits}f} [{float(r['lower90']):.{digits}f}, {float(r['upper90']):.{digits}f}]"
lines = r'''\begin{table}[htbp]
\centering
\caption{Robustness of the initial responses of GDP growth asymmetry}
\label{tab:kanzig_lp_checks}
\begingroup\small
\setlength{\tabcolsep}{4pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llcc@{}}
\hline
Sample or cutoff & Forecast year & Lead 0 & Lead 1 \\
\hline
\multicolumn{4}{l}{\textit{Panel A: Third cumulant (percentage points cubed)}} \\'''.splitlines()
for label, rows, criteria in [
    ('Baseline',main,dict(timing='deadline',cumulant='3')),
    ('Pre-Covid',robust,dict(sample='pre_covid',outcome='cumulant_3')),
    ('Cutoffs 14 days earlier',main,dict(timing='deadline_minus_14days',cumulant='3'))]:
    for h in (4,8):
        lines.append(f'{label} & '+('First' if h==4 else 'Second')+' & '+
                     ' & '.join(cell(pick(rows,h,l,**criteria)) for l in (0,1))+r' \\')
lines.extend([r'\hline',r'\multicolumn{4}{l}{\textit{Panel B: Standardized skewness (dimensionless)}} \\'])
for label,sample in [('Baseline','full'),('Pre-Covid','pre_covid')]:
    for h in (4,8):
        lines.append(f'{label} & '+('First' if h==4 else 'Second')+' & '+
            ' & '.join(cell(pick(robust,h,l,sample=sample,outcome='standardized_skewness')) for l in (0,1))+r' \\')
lines.extend(r'''\hline
\end{tabular*}
\endgroup
\par\medskip
\begin{minipage}{\textwidth}\footnotesize
\textit{Notes.} Brackets give pointwise 90\% confidence intervals. The first and second forecast years cover quarters one through four and five through eight, counting the survey quarter as quarter one. Lead zero denotes the first survey after the news. Baseline and earlier-cutoff projections use 125 origins, 1991Q4--2023Q4. Pre-Covid projections use 101 origins, 1991Q4--2017Q4, with all response dates before 2020. The pre-Covid regressions use the baseline surprise scale. The earlier-cutoff exposure uses its own standard deviation. All retain the same full-sample affine-model parameters. Intervals use standard normal critical values and Bartlett HAC standard errors with eight quarterly lags, conditional on the reconstructed outcomes.
\end{minipage}
\end{table}'''.splitlines())
(revision/'Tables/kanzig_lp_robustness.tex').write_text('\n'.join(lines)+'\n')
inputs = ['lp_responses_68_90.csv','robustness_responses_68_90.csv','numerical_checks.csv']
manifest = {'experiment':str(source),'estimation_rerun':False,
 'inputs':{n:hashlib.sha256((source/n).read_bytes()).hexdigest() for n in inputs},
 'confidence_levels':[0.68,0.90], 'bands':'pointwise normal, calendar Bartlett HAC8, n/(n-k), conditional on reconstructed cumulants',
 'scripts':['code/python/draw_paper_grayscale.py',
            'code/python/build_kanzig_lp_table.py']}
(revision/'Tables/kanzig_lp_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('GDP robustness table and provenance written.')
