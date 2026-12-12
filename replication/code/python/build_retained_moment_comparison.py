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
with (r/'Tables/tail_summary.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(summary[0]));writer.writeheader();writer.writerows(summary)

# The original score and the local residual are distinct diagnostics.
for v in fits:
    assert hashlib.md5((root/v['path']).read_bytes()).hexdigest()==v['md5']
    assert float(v['local_residual'])<1e-3
    assert v['local_check']=='TRUE'
def scientific(x):
    mantissa,exponent=f'{float(x):.2e}'.split('e')
    return '$'+mantissa+r'\times10^{'+str(int(exponent))+'}$'
def growth(k):
    return f"{np.median(errors('real_output',k,5)):.3f}"
t=['The baseline yields the smallest median absolute error for each variable and each percentile. The largest difference across specifications occurs at the 5th percentile of real GDP growth. The median error falls from {0} percentage points with two cumulants to {1} with three and rises to {2} with four. These comparisons concern the fit to survey distributions in sample.'.format(*map(growth,[2,3,4]))]
t += ['', '\\begin{table}[htbp]\\centering\\small\\setstretch{1}', '\\caption{First-order checks by number of survey cumulants}\\label{tab:retained_moment_comparison_convergence}', '\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lrrl@{}}\\toprule', 'SPF cumulants & Criterion & Maximum residual & Local check\\\\\\midrule']
for v in fits:
    t.append(' & '.join([v['moments'],f"{float(v['criterion']):,.2f}",scientific(v['local_residual']),v['method']])+r'\\')
t += [
    '\\bottomrule\\end{tabular*}\\par\\smallskip',
    '\\begin{minipage}{\\linewidth}\\footnotesize',
    'All specifications have four gamma drivers and 22 free parameters. The criterion includes the penalties for negative state updates and nonzero cycle means. Its level depends on the set of measurements and cannot be compared across rows. The last two columns report the largest absolute first-order residual in optimizer coordinates and the method used to account for binding constraints. The first Gaussian innovation variance is zero in all three fits. The tolerance is $10^{-3}$.',
    '\\end{minipage}\\end{table}',
    '',
    'The filter sets negative updates of the gamma states to zero. A finite difference that crosses zero can therefore combine derivatives from different regions of the criterion. For the two- and four-cumulant fits, the maximum absolute scores at a step of $10^{-5}$ are 0.037 and 19.22, respectively. Both exceed the tolerance in Table~\\ref{tab:retained_moment_comparison_convergence}.',
    '',
    'With two cumulants, steps of $10^{-6}$ and $5\\times10^{-7}$ preserve the sign of every update. The resulting scores agree to within $6\\times10^{-6}$. With four cumulants, three updates lie at zero to numerical precision. We check the first-order conditions separately in each of the eight adjacent regions. Within each region, we express the gradient as a linear combination of the inward normals to the binding constraints plus a residual. All multipliers are positive, and the maximum absolute residual across regions and step sizes ($4\\times10^{-6}$ and $2\\times10^{-6}$) is below the tolerance. These checks assess local optimality.',
    '',
    '\\begin{table}[htbp]\\centering\\small\\setstretch{1}',
    '\\caption{Survey-tail agreement under the retained four-driver architecture}\\label{tab:JEDC_tail_summary}\\label{tab:retained_moment_comparison}',
    '\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}llrrr@{}}\\toprule',
    'Variable & Percentile & Two cumulants & Three cumulants & Four cumulants\\\\\\midrule',
]
for var,label in [('deflator','GDP-deflator inflation'),('real_output','Real GDP growth')]:
    for percentile in [5,95]:
        cells=[f"{np.median(errors(var,k,percentile)):.3f}" for k in [2,3,4]]
        t.append(label+f' & {percentile}th & '+' & '.join(cells)+r'\\')
t += [
    '\\bottomrule\\end{tabular*}\\par\\smallskip',
    '\\begin{minipage}{\\linewidth}\\footnotesize',
    'Median absolute differences in percentage points between model percentiles and the corresponding percentiles of the smoothed SPF distributions. Each cell pools 178 observations at horizons 5Q--8Q through 2026Q4. All specifications use the same calendar weights, realized growth to date, and measurement-error adjustments. We compute model percentiles by Fourier inversion conditional on full-sample smoothed states, excluding observation noise and uncertainty about states and parameters. Table~\\ref{tab:retained_moment_comparison_convergence} reports the numerical checks.',
    '\\end{minipage}\\end{table}',
]
for count,(var,label) in enumerate([('deflator','GDP-deflator inflation'),('real_output','real GDP growth')]):
    t += [r'\begin{table}[p]\centering\small\setstretch{1}']
    if count:t.append(r'\ContinuedFloat')
    t.append(r'\caption{Distribution of absolute survey-percentile errors: '+label+r'}')
    if not count:t.append(r'\label{tab:distribution.divergence.VaR}')
    t += [r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrrr@{}}\toprule',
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
          'Absolute differences in percentage points relative to the smoothed SPF percentiles. The samples at horizons 5Q, 6Q, 7Q, and 8Q contain 45, 46, 45, and 42 observations, respectively. The pooled sample contains 178 observations. See Table~\\ref{tab:JEDC_tail_summary} for definitions.',
          r'\end{minipage}\end{table}']
(r/'Tables/retained_moment_comparison.tex').write_text('\n'.join(t)+'\n')
(r/'Tables/retained_moment_comparison_sources.json').write_text(json.dumps({'inputs':inputs,'fits':fits},indent=2)+'\n')
for var in ['deflator','real_output']:
    print(var,{k:{p:round(float(np.median(errors(var,k,p))),4) for p in [5,95]} for k in [2,3,4]})
