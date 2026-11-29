"""Replace historical moment-selection comparisons with explicit new reestimates."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
root=Path(__file__).resolve().parents[2];r=root/'output'
data=root/'estimates/moment_variants'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
fits=read(data/'estimation_summary.csv');rows=[];inputs={}
for k in [2,3,4]:
    p=data/f'tails{k}/quantiles.csv';v=read(p);assert len(v)==712
    assert all(int(a['moments'])==k for a in v)
    rows+=v;inputs[str(p.relative_to(root))]=hashlib.sha256(p.read_bytes()).hexdigest()
    checks=read(data/f'tails{k}/numerical_checks.csv')
    assert len(checks)==356
    assert max(float(a['mixture_error']) for a in checks)<1e-6
    assert max(float(a['quantile_step_error']) for a in checks)<.002
    keys={(a['variable'],a['date'],a['horizon'],a['percentile']) for a in v}
    if k==2:reference_keys=keys
    else:assert keys==reference_keys
def errors(variable,k,percentile,h=None):
    return np.array([float(v['absolute_error']) for v in rows if v['variable']==variable and
        int(v['moments'])==k and int(v['percentile'])==percentile and (h is None or int(v['horizon'])==h)])
summary=[]
for var in ['deflator','real_output']:
    for h in [5,6,7,8,None]:
        for percentile in [5,95]:
            for k in [2,3,4]:
                e=errors(var,k,percentile,h)
                summary.append({'variable':var,'horizon':'pooled' if h is None else h,
                    'percentile':percentile,'moments':k,'n':len(e),'minimum':np.min(e),
                    'q25':np.quantile(e,.25),'median':np.median(e),'q75':np.quantile(e,.75),'maximum':np.max(e)})
with (data/'tail_summary.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(summary[0]));writer.writeheader();writer.writerows(summary)

t=[r'\JEDCrev{The two- and four-moment variants below are new ten-minute reestimates, each alternating \texttt{nlminb}, Nelder--Mead, and BFGS. Neither has passed the saved first-order convergence screen; their tail comparisons are therefore exploratory. The retained three-moment estimate is unchanged. We do not use differences between these objective values to rank models, since their measurement sets differ.}',
 r'\begin{table}[htbp]\centering\small\setstretch{1}',
 r'\caption{\JEDCrev{Numerical status of the moment-selection comparisons}}\label{tab:retained_moment_comparison_convergence}',
 r'\begin{tabular}{lrrrl}\toprule',r'SPF cumulants & Criterion & Maximum score & Search time & Screen\\\midrule']
for v in fits:
    k=int(v['moments']);score=float(v['max_score']);time='retained fit' if k==3 else f"{float(v['seconds'])/60:.0f} minutes"
    t.append(f"{k} & {float(v['criterion']):,.2f} & {score:.3g} & {time} & "+('passed' if v['screen']=='TRUE' else 'not passed')+r'\\')
t += [r'\bottomrule\end{tabular}\par\smallskip',r'\begin{minipage}{\linewidth}\footnotesize',
 r'\JEDCrev{Every fit has 22 estimated coordinates and four gamma drivers. The criterion includes its saved negative-state and cycle penalties and is not comparable across measurement sets. Scores are measured in the invertible optimizer coordinates used by the search, with an appropriate one-sided check at a variance boundary; the reported variant scores are the final available screening checks. Failure of a screen precludes a convergence claim or new standard-error inference.}',
 r'\end{minipage}\end{table}',
 r'\begin{table}[htbp]\centering\small\setstretch{1}',
 r'\caption{\JEDCrev{Survey-tail agreement under the retained four-driver architecture}}\label{tab:JEDC_tail_summary}\label{tab:retained_moment_comparison}',
 r'\begin{tabular}{llrrr}\toprule',r'Variable & Percentile & Two cumulants & Three cumulants & Four cumulants\\\midrule']
for var,label in [('deflator','GDP-deflator inflation'),('real_output','Real GDP growth')]:
    for percentile in [5,95]:
        cells=[f"{np.median(errors(var,k,percentile)):.3f}" for k in [2,3,4]]
        t.append(label+f' & {percentile}th & '+' & '.join(cells)+r'\\')
t += [r'\bottomrule\end{tabular}\par\smallskip',r'\begin{minipage}{\linewidth}\footnotesize',
 r'\JEDCrev{Median absolute differences in percentage points between conditional model percentiles and the same cached SPF Gaussian-mixture percentiles. Each cell pools 178 available survey observations across calendar 5Q--8Q through 2026Q4. The three-moment column uses the retained full-sample estimate. Two- and four-moment columns are exploratory reestimates without verified convergence. Known past growth and calendar weights are identical across comparisons; 4Q is excluded. Adjusted-bin dates are retained, with the selected measurement-error multipliers; the cached mixtures are reconstructed and their first four moments verified, without refitting them. Model densities are Fourier inversions at full-sample smoothed states and exclude observation noise and posterior parameter or state uncertainty. These are survey-fit errors, not realized forecast losses.}',
 r'\end{minipage}\end{table}']
for count,(var,label) in enumerate([('deflator','GDP-deflator inflation'),('real_output','real GDP growth')]):
    t += [r'\begin{table}[p]\centering\small\setstretch{1}']
    if count:t.append(r'\ContinuedFloat')
    t.append(r'\caption{\JEDCrev{Distribution of absolute survey-percentile errors: '+label+r'}}')
    if not count:t.append(r'\label{tab:distribution.divergence.VaR}')
    t += [r'\begin{tabular*}{\linewidth}{@{}ll@{\extracolsep{\fill}}rrrrrr@{}}\toprule',
          r' & & \multicolumn{2}{c}{Two cumulants} & \multicolumn{2}{c}{Three cumulants} & \multicolumn{2}{c}{Four cumulants}\\',
          r'Calendar & Statistic & 5th & 95th & 5th & 95th & 5th & 95th\\\midrule']
    for h in [5,6,7,8,None]:
        for stat,desc in [('minimum','Minimum'),('q25','25th percentile'),('median','Median'),('q75','75th percentile'),('maximum','Maximum')]:
            cells=[]
            for k in [2,3,4]:
                for percentile in [5,95]:
                    v=next(v for v in summary if v['variable']==var and v['moments']==k and v['percentile']==percentile and v['horizon']==('pooled' if h is None else h))
                    cells.append(f"{v[stat]:.3f}")
            t.append(('Pooled' if h is None else f'{h}Q')+' & '+desc+' & '+' & '.join(cells)+r'\\')
        if h is not None:t.append(r'\addlinespace')
    t += [r'\bottomrule\end{tabular*}\par\smallskip',r'\begin{minipage}{\linewidth}\footnotesize',
          r'\JEDCrev{Percentage-point absolute errors relative to smoothed SPF percentiles. Sample sizes at 5Q, 6Q, 7Q, and 8Q are 45, 46, 45, and 42, respectively, for each variable and fit; the pooled sample has 178 observations. Definitions, numerical status, and qualifications follow Table~\ref{tab:JEDC_tail_summary}.}',
          r'\end{minipage}\end{table}']
(r/'Tables/retained_moment_comparison.tex').write_text('\n'.join(t)+'\n')
(r/'Tables/retained_moment_comparison_sources.json').write_text(json.dumps({'architecture':'retained four-driver, 22 parameters',
 'baseline_fit_md5':'bcefbc9ed535067dd46807950fabafb2','estimation_summary':fits,
 'variant_convergence_verified':False,'quantiles_checked':len(rows),'input_sha256':inputs},indent=2)+'\n')
for var in ['deflator','real_output']:
    print(var,{k:{p:round(float(np.median(errors(var,k,p))),4) for p in [5,95]} for k in [2,3,4]})
