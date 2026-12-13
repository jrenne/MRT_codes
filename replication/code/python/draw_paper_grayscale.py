"""Publication figures in grayscale from frozen outputs, without ggplot."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
import sys
import os
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/"output"/".mplcache"))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter, PercentFormatter

root=Path(__file__).resolve().parents[2]
r=root/'output'
out=r/'Figures_JEDC'
frozen=root/'estimates'
fit=frozen/'retained'
inputs={}
def read(path):
    inputs[str(path.relative_to(root))]=hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as f:return list(csv.DictReader(f))
def a(rows,key):return np.array([float(v[key]) if v[key] not in ['NA',''] else np.nan for v in rows])
def dates(rows):return np.array([np.datetime64(v['date']) for v in rows])
plt.rcdefaults()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13.5,'axes.labelsize':13,
 'axes.titlesize':14,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
 'axes.spines.left':False,'axes.spines.bottom':False,'xtick.labelsize':11,'ytick.labelsize':11,
 'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','axes.unicode_minus':False})
def tidy(ax,zero=False):
    ax.set_axisbelow(True);ax.grid(axis='y',color='0.88',lw=.55)
    ax.tick_params(length=0,pad=5)
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    if zero:ax.axhline(0,color='0.45',lw=.8,ls=(0,(4,3)),zorder=1)
def save(fig,name):
    fig.savefig(out/name,bbox_inches='tight',pad_inches=.1)
    plt.close(fig)

legend=[Line2D([],[],color='0.1',marker='o',markersize=3,lw=1.5,label='Estimate'),
        Patch(facecolor='0.58',label='68% interval'),Patch(facecolor='0.88',label='90% interval')]
def lp(rows,var,name):
    d=[v for v in rows if v['variable']==var]
    assert len(d)==54
    fig,axs=plt.subplots(3,2,figsize=(10.4,7.6),sharex=True)
    fig.subplots_adjust(left=.13,right=.98,bottom=.11,top=.88,hspace=.28,wspace=.15)
    for row in range(3):
        data=[v for v in d if int(v['cumulant'])==row+1]
        lo=min(a(data,'lower90').min(),0);hi=max(a(data,'upper90').max(),0)
        pad=max(hi-lo,.01)*.09
        for col,h in enumerate([4,8]):
            ax=axs[row,col];b=sorted([v for v in data if int(v['horizon'])==h],key=lambda v:int(v['lp_lead']))
            x=a(b,'lp_lead');assert len(b)==9
            assert np.all(a(b,'lower90')<=a(b,'lower68')) and np.all(a(b,'upper90')>=a(b,'upper68'))
            ax.fill_between(x,a(b,'lower90'),a(b,'upper90'),color='0.88',linewidth=0)
            ax.fill_between(x,a(b,'lower68'),a(b,'upper68'),color='0.58',linewidth=0)
            ax.plot(x,a(b,'estimate'),color='0.08',marker='o',ms=3,lw=1.6)
            tidy(ax,True);ax.set_ylim(lo-pad,hi+pad);ax.set_xticks([0,2,4,6,8]);ax.set_xlim(-.12,8.12)
            if row==0:ax.set_title(['One-year maturity','Two-year maturity'][col],pad=12)
            if col==0:ax.set_ylabel(['Mean\n(pp)','Variance\n(pp squared)','Third cumulant\n(pp cubed)'][row])
            else:ax.tick_params(labelleft=False)
    fig.legend(handles=legend,ncol=3,loc='upper center',bbox_to_anchor=(.55,.99),frameon=False,fontsize=12)
    fig.supxlabel('Quarters after the first exposed survey',y=.02,fontsize=13)
    save(fig,name)

k=read(frozen/'oil_news/lp_responses_68_90.csv')
kr=read(frozen/'oil_news/robustness_responses_68_90.csv')
pre=[]
for v in kr:
    if v['sample']=='pre_covid' and v['outcome'].startswith('cumulant_'):
        v=v.copy();v['cumulant']=v['outcome'].split('_')[-1];pre.append(v)
p=read(frozen/'uncertainty_news/lp_responses_68_90.csv')
for var,stem in [('deflator','inflation'),('real_output','gdp')]:
    lp([v for v in k if v['timing']=='deadline'],var,f'kanzig_lp_{stem}.pdf')
    lp(pre,var,f'kanzig_lp_{stem}_pre_covid.pdf')
    for sample,suffix in [('full',''),('pre_covid','_pre_covid')]:
        lp([v for v in p if v['specification']=='baseline' and v['sample']==sample and int(v['cumulant'])<=3],var,f'piffer_lp_{stem}{suffix}.pdf')

# A common scale makes the event-deletion comparison explicit.
specs=[('baseline','full','Full sample (129)'),('baseline','pre_covid','Pre-Covid (101)'),
 ('without_top_1','full','Without 9/11 (124)'),('without_top_1','pre_covid','Pre-Covid without 9/11 (96)'),
 ('without_top_3','full','Without top three (114)'),('without_top_4','full','Without top four (109)')]
fig,axs=plt.subplots(1,2,figsize=(10.4,5.3),sharex=True,sharey=True)
fig.subplots_adjust(left=.30,right=.98,bottom=.17,top=.85,wspace=.15)
for ax,h in zip(axs,[4,8]):
    for i,(spec,sample,label) in enumerate(specs):
        b=[v for v in p if v['specification']==spec and v['sample']==sample and v['variable']=='real_output' and int(v['cumulant'])==3 and int(v['lp_lead'])==0 and int(v['horizon'])==h]
        assert len(b)==1;v=b[0];y=5-i
        ax.plot([float(v['lower90']),float(v['upper90'])],[y,y],lw=2,color='.75',solid_capstyle='butt')
        ax.plot([float(v['lower68']),float(v['upper68'])],[y,y],lw=5,color='.35',solid_capstyle='butt')
        ax.plot(float(v['estimate']),y,'o',color='black',mfc='white',ms=5)
    ax.axvline(0,color='.45',ls='--',lw=.8);ax.grid(axis='x',color='.9',lw=.5)
    ax.set_yticks(range(6),list(reversed([s[2] for s in specs])));ax.tick_params(length=0)
    ax.set_ylim(-.5,5.5);ax.set_title('One-year maturity' if h==4 else 'Two-year maturity')
axs[1].tick_params(labelleft=False)
fig.supxlabel('Initial third-cumulant response (pp cubed)',y=.03)
save(fig,'piffer_lp_event_sensitivity.pdf')

c=read(fit/'fitted_cumulants.csv')
fit_handles=[Line2D([],[],color='.08',lw=1.5,label='Model'),Line2D([],[],color='.3',marker='o',mfc='white',ls='',ms=4,label='SPF')]
def fit_panel(ax,rows,cum,label=True):
    b=sorted([v for v in rows if v['cumulant']==cum],key=lambda v:v['date']);x=dates(b)
    ax.plot(x,a(b,'smoothed_fit'),color='.08',lw=1.15)
    ax.plot(x,a(b,'observed'),'o',mfc='white',mec='.35',mew=.8,ms=3.2,zorder=3)
    tidy(ax,zero=cum=='k3rd');ax.xaxis.set_major_locator(mdates.YearLocator(10))
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
    if label:ax.set_ylabel({'pe':'Mean\n(pp)','var':'Variance\n(pp squared)','k3rd':'Third cumulant\n(pp cubed)'}[cum])
for h,name in [(8,'retained_fit_main.pdf'),(4,'retained_fit_4q.pdf')]:
    fig,axs=plt.subplots(3,2,figsize=(10.4,7.5),sharex=True)
    fig.subplots_adjust(left=.14,right=.98,bottom=.07,top=.88,hspace=.27,wspace=.25)
    for col,var in enumerate(['deflator','real_output']):
        rows=[v for v in c if v['variable']==var and int(v['horizon'])==h]
        for row,cum in enumerate(['pe','var','k3rd']):fit_panel(axs[row,col],rows,cum,col==0)
        axs[0,col].set_title('GDP-deflator inflation' if col==0 else 'Real GDP growth',pad=12)
    fig.legend(handles=fit_handles,loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.55,.99))
    save(fig,name)
for var,stem in [('deflator','deflator'),('real_output','output')]:
    for block,(h1,h2) in enumerate([(5,6),(7,8)]):
        fig,axs=plt.subplots(3,2,figsize=(10.4,7.5),sharex=True)
        fig.subplots_adjust(left=.14,right=.98,bottom=.07,top=.88,hspace=.27,wspace=.25)
        for col,h in enumerate([h1,h2]):
            rows=[v for v in c if v['variable']==var and int(v['horizon'])==h]
            for row,cum in enumerate(['pe','var','k3rd']):fit_panel(axs[row,col],rows,cum,col==0)
            axs[0,col].set_title(f'Calendar {h}Q',pad=12)
        fig.legend(handles=fit_handles,loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.55,.99))
        suffix='' if block==0 else '_continued'
        save(fig,f'retained_fit_{stem}{suffix}.pdf')

# Joint risks must come from the retained 22-parameter model, never the reference.
import runpy
runpy.run_path(str(root/'code/python/draw_retained_joint_risk.py'),run_name='__main__')
joint_manifest=json.loads((r/'Tables/retained_joint_risk_figure_sources.json').read_text())
assert joint_manifest['fit_md5']=='bcefbc9ed535067dd46807950fabafb2'
inputs.update(joint_manifest['input_sha256'])

# Descriptive outputs also come from the frozen retained fit.
runpy.run_path(str(root/'code/python/draw_retained_descriptives.py'),run_name='__main__')
descriptive_manifest=json.loads((r/'Tables/retained_descriptive_sources.json').read_text())
assert descriptive_manifest['fit_md5']=='bcefbc9ed535067dd46807950fabafb2'
inputs.update(descriptive_manifest['input_sha256'])
runpy.run_path(str(root/'code/python/draw_main_density_fit.py'),run_name='__main__')
main_density_manifest=json.loads((r/'Tables/main_density_figure_sources.json').read_text())
inputs.update(main_density_manifest['input_sha256'])

# Use the previously validated inference, without computing any new SEs.
se=read(fit/'uncertainty/standard_errors.csv')
names={
 'delta.t3':r'\delta_{3,T}^{(\pi)}','delta.t4':r'\delta_{4,T}^{(\pi)}',
 'delta.t7':r'\delta_{3,T}^{(\Delta y)}','delta.t8':r'\delta_{4,T}^{(\Delta y)}',
 'delta.c2':r'\delta_{2,C}^{(\pi)}','delta.c7':r'\delta_{3,C}^{(\Delta y)}',
 'delta.c4':r'\delta_{4,C}^{(\pi)}','delta.c5':r'\delta_{1,C}^{(\Delta y)}',
 'Theta30':r'\theta_2','Theta1':r'\theta_1',
 'Amplitude.z1':r'10^4 A_1','Amplitude.z2':r'10^4 A_2',
 'nu1':r'\nu_1','nu2':r'\nu_2','nu3':r'\nu_3','nu4':r'\nu_4',
 'phi1':r'\varphi_{1,1}','phi7':r'\varphi_{2,2}','phi13':r'\varphi_{3,3}','phi19':r'\varphi_{4,4}',
 'pi.bar1':r'\rho^{(\pi)}','pi.bar2':r'\rho^{(\Delta y)}',
 'Var.Y3':r'\MRTvar(\mathcal Y_3)','Var.Y4':r'\MRTvar(\mathcal Y_4)'}
for i,j in enumerate([1,6,11,16],1):names[f'Phi.Y.r{j}']=rf'\phi_{{{i},{i}}}'
for i in range(1,5):names[f'Gamma.Y0.r{i}']=rf'\sigma_{i}^2'
free={v['parameter'] for v in read(fit/'parameters.csv') if v['estimated']=='TRUE'}
assert len(free)==22
tex=['\\begin{table}[ph]\\centering\\small\\setstretch{1}','\\caption{Baseline parameter estimates and conditional standard errors}\\label{tab:retained_parameters}',
 r'\begin{tabular*}{\textwidth}{@{}l@{\extracolsep{\fill}}rrl@{}}\toprule',r'Parameter & Estimate & HAC standard error & Status\\\midrule']
for v in se:
    key=v['parameter'];scale=1e4 if key.startswith('Amplitude.') else 1
    val=float(v['estimate'])*scale
    # Estimates and standard errors use the same precision within each row.
    decimals = {'delta.t4':4,'delta.c7':2,'Phi.Y.r16':4,'Gamma.Y0.r1':0,
                'Amplitude.z1':1,'Amplitude.z2':2,'nu3':4,'Theta1':4,
                'nu1':2,'Gamma.Y0.r3':4,'Var.Y4':0}.get(key,3)
    se_value=v['se_hac4_targets_estimated']
    error='--' if se_value=='NA' else f"{float(se_value)*scale:.{decimals}f}"
    status='estimated' if key in free else 'derived'
    if key=='Phi.Y.r16':status='fixed'
    if key=='Gamma.Y0.r1':status='boundary'
    tex.append(f"${names[key]}$ & ${val:.{decimals}f}$ & ${error}$ & {status}\\\\")
tex += r'''\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\textwidth}\footnotesize
\textit{Notes.} $\phi_{i,i}$ and $\varphi_{j,j}$ denote factor and gamma persistence, respectively. The estimates and standard errors for $A_j=\theta_1^2\nu_j$ ($j=1,2$) are multiplied by $10^4$. Online Appendix~\ref{OA-app:matrixRepresentMathcalY} gives the loading and scale normalizations. HAC standard errors use a Bartlett kernel with four quarterly lags and account for uncertainty in the sample moments and their covariance with the likelihood scores. Inference is conditional on $\sigma_1^2=0$. Dashes indicate that no symmetric standard error is reported. Of the 22 parameters estimated by quasi-maximum likelihood, 21 have interior estimates (\emph{estimated}) and one reaches its lower bound (\emph{boundary}). We set $\phi_{4,4}$ before estimation (\emph{fixed}). Section~\ref{sub.sec:identification_JEDC} explains how the five sample moments and the estimated parameters determine the nine quantities labeled \emph{derived}.
\end{minipage}\end{table}'''.splitlines()
(r/'Tables/retained_parameters_compact.tex').write_text('\n'.join(tex)+'\n')
assert hashlib.md5((fit/'fit.rds').read_bytes()).hexdigest()=='bcefbc9ed535067dd46807950fabafb2'
(r/'Tables/grayscale_figure_sources.json').write_text(json.dumps({'engine':'Matplotlib','palette':'grayscale','estimation_rerun':False,'input_sha256':inputs},indent=2)+'\n')
print('Grayscale figures and retained-parameter table exported from frozen outputs.')
