"""Grayscale paper figures from the verified retained model; no ggplot."""
from pathlib import Path
import csv, hashlib, json, os, sys
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/"output"/".mplcache"))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parents[2];r=root/'output'
data=root/'data/derived/descriptives';out=r/'Figures_JEDC'
fit=root/'estimates/retained'
assert hashlib.md5((fit/'fit.rds').read_bytes()).hexdigest()=='bcefbc9ed535067dd46807950fabafb2'
inputs={};generated=[]
def read(p):
    inputs[str(p.relative_to(root))]=hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open() as f:return list(csv.DictReader(f))
def a(d,k):return np.array([float(v[k]) if v[k] not in ['NA',''] else np.nan for v in d])
def dates(d,k='date'):return np.array([np.datetime64(v[k]) for v in d])
plt.rcdefaults()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.titlesize':13,
 'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
 'axes.spines.left':False,'axes.spines.bottom':False,'axes.unicode_minus':False,'pdf.fonttype':42})
def tidy(ax,zero=False,time=True):
    ax.grid(axis='y',color='.89',lw=.55);ax.set_axisbelow(True);ax.tick_params(length=0)
    ax.yaxis.set_major_locator(MaxNLocator(4))
    if time:
        ax.xaxis.set_major_locator(mdates.YearLocator(10));ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
    if zero:ax.axhline(0,color='.45',lw=.7,ls='--')
def save(fig,name):
    fig.savefig(out/name,bbox_inches='tight',pad_inches=.1);plt.close(fig);generated.append(name)

s=read(data/'states.csv')
for stem,group in [('Y',[f'Y{i}' for i in range(1,5)]),('z',[f'z{i}' for i in range(1,5)])]:
    fig,axs=plt.subplots(2,2,figsize=(10.4,6.0),sharex=True)
    fig.subplots_adjust(left=.09,right=.98,bottom=.08,top=.86,hspace=.28,wspace=.22)
    for ax,label in zip(axs.flat,group):
        d=[v for v in s if v['factor']==label];x=dates(d);m=a(d,'estimate');sd=a(d,'se')
        ax.fill_between(x,m-1.95996398454*sd,m+1.95996398454*sd,color='.89',lw=0)
        ax.fill_between(x,m-.99445788321*sd,m+.99445788321*sd,color='.62',lw=0)
        ax.plot(x,m,color='.08',lw=1.2);ax.set_title(label);tidy(ax,True)
    fig.legend(handles=[Line2D([],[],color='.08',label='Smoothed state'),Patch(color='.62',label='68% interval'),
                        Patch(color='.89',label='95% interval')],loc='upper center',ncol=3,frameon=False)
    save(fig,f'retained_{stem}_factors.pdf')

d=read(data/'trend_cycle.csv');fig,axs=plt.subplots(2,2,figsize=(10.4,6.3),sharex=True)
fig.subplots_adjust(left=.11,right=.98,bottom=.07,top=.88,hspace=.28,wspace=.25)
for row,(var,title) in enumerate([('deflator','GDP deflator'),('real_output','Real GDP')]):
    b=[v for v in d if v['variable']==var];x=dates(b)
    axs[row,0].plot(x,a(b,'level_log_points'),color='.08',lw=1.4)
    axs[row,0].plot(x,a(b,'trend_log_points'),color='.45',ls='--',lw=1.5)
    axs[row,1].plot(x,a(b,'cycle_log_points'),color='.08',lw=1.4)
    axs[row,0].set_title(title+': level and trend');axs[row,1].set_title(title+': cycle')
    axs[row,0].set_ylabel('100 x log(level / base)');axs[row,1].set_ylabel('Log points')
    for col in range(2):tidy(axs[row,col],col==1)
fig.legend(handles=[Line2D([],[],color='.08',label='Model level / cycle'),Line2D([],[],color='.45',ls='--',label='Trend')],
           loc='upper center',ncol=2,frameon=False)
save(fig,'retained_trend_cycle.pdf')

curves=read(data/'densities/densities.csv');bins=read(data/'densities/histograms.csv')
def density_fig(var,years,model,name):
    fig,axs=plt.subplots(1,3,figsize=(10.4,3.45))
    fig.subplots_adjust(left=.07,right=.99,bottom=.20,top=.77,wspace=.27)
    for ax,year in zip(axs,years):
        ds=f'{year}-10-15';b=[v for v in bins if v['variable']==var and v['date']==ds]
        d=[v for v in curves if v['variable']==var and v['date']==ds]
        assert b and d
        ax.bar(a(b,'lower'),a(b,'density'),width=a(b,'upper')-a(b,'lower'),align='edge',
               color='.83',edgecolor='white',linewidth=.6)
        ax.plot(a(d,'x'),a(d,'mixture_density'),color='.35',ls=':',lw=1.7)
        if model:ax.plot(a(d,'x'),a(d,'model_density'),color='.05',lw=1.5)
        ax.set_xlim(min(a(b,'lower'))-.3,max(a(b,'upper'))+.3);ax.set_ylim(bottom=0)
        ax.set_title(f'{year}Q4');ax.set_xlabel('Annual growth (%)');tidy(ax,time=False)
    axs[0].set_ylabel('Density')
    handles=[Patch(color='.83',label='SPF histogram'),Line2D([],[],color='.35',ls=':',lw=1.7,label='SPF Gaussian mixture')]
    if model:handles.append(Line2D([],[],color='.05',lw=1.5,label='Retained model'))
    fig.legend(handles=handles,ncol=len(handles),loc='upper center',frameon=False,fontsize=11)
    save(fig,name)
for var,stem in [('deflator','deflator'),('real_output','gdp')]:
    density_fig(var,[1985,2007,2017],True,f'retained_density_{stem}.pdf')
    density_fig(var,[2015,2016,2017],False,f'survey_density_{stem}_low.pdf')
    density_fig(var,[2020,2021,2022],False,f'survey_density_{stem}_high.pdf')

c=read(fit/'fitted_cumulants.csv')
for var,stem in [('deflator','deflator'),('real_output','gdp')]:
    b=[v for v in c if v['variable']==var and int(v['horizon'])==8]
    grouped={k:sorted([v for v in b if v['cumulant']==k],key=lambda v:v['date']) for k in ['pe','var','k3rd']}
    fig,axs=plt.subplots(3,1,figsize=(10.4,6.3),sharex=True)
    fig.subplots_adjust(left=.12,right=.98,bottom=.07,top=.89,hspace=.22)
    for ax,k,label in zip(axs,['pe','var','k3rd'],['Mean (pp)','Variance (pp squared)','Skewness']):
        d=grouped[k];model=a(d,'smoothed_fit');obs=a(d,'observed')
        if k=='k3rd':
            model=model/a(grouped['var'],'smoothed_fit')**1.5
            obs=obs/a(grouped['var'],'observed')**1.5
        ax.plot(dates(d),model,color='.08',lw=1.2)
        ax.plot(dates(d),obs,'o',color='.35',mfc='white',ms=3,mew=.7)
        ax.set_ylabel(label);tidy(ax,k=='k3rd')
    fig.legend(handles=[Line2D([],[],color='.08',label='Retained model'),Line2D([],[],marker='o',mfc='white',
        color='.35',ls='',label='SPF')],ncol=2,loc='upper center',frameon=False)
    save(fig,f'retained_moment_skewness_{stem}.pdf')

loadings=read(fit/'standardized_loadings/standardized_loadings.csv')
lines=[r'\begin{table}[htbp]\centering\small\setstretch{1}',
 r'\caption{\JEDCrev{Standardized trend-increment and cycle loadings}}\label{tab:standardized_loadings}',
 r'\begin{tabular}{llrrrr}\toprule',r'Variable & Component & $\mathcal Y_1$ & $\mathcal Y_2$ & $\mathcal Y_3$ & $\mathcal Y_4$\\\midrule']
for var,label in [('deflator','Inflation'),('real_output','GDP growth')]:
    for comp,desc in [('trend_increment','Trend increment'),('cycle','Cycle level')]:
        row=sorted([v for v in loadings if v['variable']==var and v['component']==comp],key=lambda v:v['factor'])
        assert len(row)==4
        cells=[]
        for v in row:
            cells.append(r'$0$ (restricted)' if v['status']=='structural_zero' else
                         f"${float(v['standardized_loading']):.3f}$ (${float(v['se_hac4']):.3f}$)")
        lines.append(label+' & '+desc+' & '+' & '.join(cells)+r'\\')
lines += [r'\bottomrule\end{tabular}\par\smallskip',r'\begin{minipage}{\linewidth}\footnotesize',
 r'\JEDCrev{Each loading is multiplied by the unconditional standard deviation of its factor. Parentheses report the saved Bartlett HAC4 standard error, including uncertainty in factor variances, empirical moment targets, and their covariances with the loadings. Structural zeros are restrictions. Nonzero raw normalizations still have standardized-loading uncertainty. Units are percentage points per factor standard deviation. Inference conditions on the fixed persistence and active variance boundary of the retained 22-parameter estimate without $z_5$.}',
 r'\end{minipage}\end{table}']
(r/'Tables/retained_standardized_loadings.tex').write_text('\n'.join(lines)+'\n')
(r/'Tables/retained_descriptive_sources.json').write_text(json.dumps({'fit_md5':'bcefbc9ed535067dd46807950fabafb2',
 'estimated_parameters':22,'gamma_drivers':4,'states':'full-sample Kalman-RTS smoothed',
 'bands':'pointwise 68% and 95%, Kalman-RTS Gaussian approximation, no parameter uncertainty',
 'generated_figures':generated,'input_sha256':inputs,'estimation_rerun':False},indent=2)+'\n')
print('Exported',len(generated),'grayscale figures and the retained standardized-loading table.')
