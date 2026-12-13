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
diagnostics=root/'estimates/diagnostics'
for file in ['paired.csv','projections.csv','heldout.csv']:
    p=diagnostics/file
    inputs[str(p.relative_to(root))]=hashlib.sha256(p.read_bytes()).hexdigest()
dates={int(x['cumulants']):x for x in read(diagnostics/'projections.csv')}
paired={(x['sample'],x['v'],int(x['p']),int(x['other'])):x
        for x in read(diagnostics/'paired.csv') if x['L']=='2'}
heldout={(x['variable'], int(x['percentile']), int(x['moments'])):float(x['absolute_error'])
         for x in read(diagnostics/'heldout.csv')}

def wins(percentile, alternative):
    def keyed(order):
        return {(v['date'],v['horizon']):float(v['absolute_error']) for v in rows
            if int(v['moments'])==order and v['variable']=='real_output'
            and int(v['percentile'])==percentile}
    a,b=keyed(3),keyed(alternative)
    assert a.keys()==b.keys()
    return sum(a[k]<b[k] for k in a)

n=len(errors('real_output',3,5))
n52,n54,n952,n954=[wins(p,k) for p in (5,95) for k in (2,4)]
t=[f'''The three-cumulant specification has the lowest median absolute error in all four comparisons pooled across horizons. For GDP growth, its 5th percentile is closer to the survey than that of the two-cumulant specification on {n52} of {n} dates and closer than that of the four-cumulant specification on {n54} dates. At the 95th percentile, the corresponding counts are {n952} and {n954}.''','']
t += r'''\begin{table}[htbp]\centering\small\setstretch{1}
\caption{Gamma state constraints and first-order checks by specification}\label{tab:retained_moment_comparison_convergence}
\setlength{\tabcolsep}{3pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrl@{}}\toprule
& & \multicolumn{2}{c}{Negative updates} & & \\
\cmidrule(lr){3-4}
Cumulants & Criterion & Dates & Penalty & Max.\ residual & Local check\\\midrule'''.splitlines()
methods={2:'Smaller steps',3:'Boundary check',4:'Eight regions'}
for v in fits:
    k=int(v['moments'])
    penalty=float(dates[k]['penalty'])
    assert abs(penalty-float(v['negative_state_penalty']))<1e-8
    value='$<0.01$' if penalty<.01 else f'{penalty:.2f}' if penalty<1 else f'{penalty:.1f}'
    t.append(' & '.join([str(k),f"{float(v['criterion']):,.1f}",dates[k]['negative_updates'],
                         value,scientific(v['local_residual']),methods[k]])+r'\\')
d2,d3,d4=[dates[k]['negative_updates'] for k in (2,3,4)]
total=dates[3]['sample']
t += r'''\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
\textit{Notes.} Each specification has four gamma drivers and 22 free parameters. The criterion includes penalties for negative gamma updates and absolute cycle means above 0.5 percentage points. Its level depends on the measurements used and cannot be compared across rows. The third and fourth columns give the number of dates with at least one negative gamma update and the total penalty for such updates. The last two columns report the maximum absolute first-order residual in optimizer coordinates and the local check used. The tolerance is $10^{-3}$. The first Gaussian innovation variance is zero in all three fits.
\end{minipage}\end{table}'''.splitlines()
t += ['',fr'''The filter sets at least one negative gamma update to zero on {d4} of {total} dates with four cumulants, compared with {d3} in the baseline and {d2} with two cumulants (Table~\ref{{tab:retained_moment_comparison_convergence}}). The comparison of tail fit alone cannot separate the effects of adding the fourth cumulant from those of the more frequent corrections.''','']
t += r'''The projection makes the criterion piecewise smooth. A finite difference that crosses zero can combine derivatives from different regions. At a step of $10^{-5}$, the maximum absolute scores are 0.037 and 19.2 for the two- and four-cumulant fits, respectively.

With two cumulants, steps of $10^{-6}$ and $5\times10^{-7}$ preserve the sign of every update. The scores agree to within $6\times10^{-6}$. With four cumulants, three updates lie at zero to numerical precision before projection. In each of the eight adjacent regions, we express the gradient as a linear combination of the inward normals to the binding constraints plus a residual. All multipliers are positive and all residuals are below the tolerance at steps of $4\times10^{-6}$ and $2\times10^{-6}$.

\begin{table}[htbp]\centering\small\setstretch{1}
\caption{Median absolute percentile errors at horizons 5Q--8Q}\label{tab:JEDC_tail_summary}\label{tab:retained_moment_comparison}
\setlength{\tabcolsep}{3pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrcc@{}}\toprule
 & & \multicolumn{3}{c}{Median absolute error} & \multicolumn{2}{c}{95\% interval for reduction}\\
\cmidrule(lr){3-5}\cmidrule(l){6-7}
Variable & Percentile & Two & Three & Four & Two minus three & Four minus three\\\midrule'''.splitlines()

def tail_rows(sample):
    digits=3 if sample=='est' else 2
    for var,label in [('deflator','GDP-deflator inflation'),('real_output','Real GDP growth')]:
        for p in [5,95]:
            values={k:float(np.median(errors(var,k,p))) if sample=='est'
                    else heldout[var,p,k] for k in [2,3,4]}
            cells=[f'{values[k]:.2f}' for k in [2,3,4]]
            for k in (2,4):
                obs=paired[sample,var,p,k]
                assert abs(float(obs['other_median'])-values[k])<1e-7
                assert abs(float(obs['baseline'])-values[3])<1e-7
                lo,hi=float(obs['lower']),float(obs['upper'])
                cells.append(f'$[{lo:.{digits}f},{hi:.{digits}f}]$')
            yield ' & '.join([label,f'{p}th',*cells])+r'\\'

t += list(tail_rows('est'))
t += r'''\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
\textit{Notes.} Two, three, and four refer to the number of survey cumulants used in estimation. Errors are absolute differences in percentage points between model and survey percentiles, pooled over 178 observations at 5Q--8Q. Each interval concerns the reduction in median error obtained by using three cumulants instead of the indicated alternative. Positive values favor the baseline. The paired bootstrap holds the estimated parameters and smoothed states fixed. The model percentiles use Fourier inversion without observation noise. Table~\ref{tab:retained_moment_comparison_convergence} reports the first-order checks.
\end{minipage}\end{table}'''.splitlines()
# The four-quarter table is embedded in the appendix. Check all of its numeric rows.
appendix=(root/'paper/main_Dec2026_OnlineAppendix_JEDC.tex').read_text()
four_rows=list(tail_rows('out'))
assert '\n'.join(four_rows) in appendix
(r/'Tables/heldout_rows.tex').write_text('\n'.join(four_rows)+'\n')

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
