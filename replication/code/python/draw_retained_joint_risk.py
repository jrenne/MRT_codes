"""Grayscale figures for the retained 22-parameter joint-risk calculations."""
from pathlib import Path
import csv
import hashlib
import json
import os
import sys
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/"output"/".mplcache"))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator,PercentFormatter

root=Path(__file__).resolve().parents[2]
r=root/'output';out=r/'Figures_JEDC'
data=root/'data/derived/joint_risk'
fit=root/'estimates/retained/fit.rds'
assert hashlib.md5(fit.read_bytes()).hexdigest()=='bcefbc9ed535067dd46807950fabafb2'
inputs={}
def read(name):
    path=data/name;inputs[str(path.relative_to(root))]=hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as f:return list(csv.DictReader(f))
def a(rows,key):return np.array([float(v[key]) if v[key] not in ('NA','') else np.nan for v in rows])
def dates(rows):return np.array([np.datetime64(v['date']) for v in rows])
def tidy(ax):
    ax.set_axisbelow(True);ax.grid(axis='y',color='.88',lw=.55)
    ax.tick_params(length=0,pad=5);ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.xaxis.set_major_locator(mdates.YearLocator(10));ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
def save(fig,name):
    fig.savefig(out/name,bbox_inches='tight',pad_inches=.12);plt.close(fig)
plt.rcdefaults()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13.5,'axes.labelsize':13,
 'axes.titlesize':14,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
 'axes.spines.left':False,'axes.spines.bottom':False,'xtick.labelsize':11,'ytick.labelsize':11,
 'pdf.fonttype':42,'ps.fonttype':42,'axes.unicode_minus':False,'savefig.facecolor':'white'})

c=read('conditional_correlations.csv')
fig,ax=plt.subplots(figsize=(10.4,4.4));fig.subplots_adjust(left=.10,right=.98,bottom=.12,top=.84)
for h,style,col in [(1,'-','.05'),(4,'--','.35'),(8,':','.6')]:
    b=sorted([v for v in c if int(v['horizon'])==h],key=lambda v:v['date'])
    ax.plot(dates(b),a(b,'correlation'),color=col,lw=1.7,ls=style,label=f'Endpoint: {h} quarter'+('s' if h!=1 else ''))
tidy(ax);ax.set_ylim(bottom=0);ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
ax.set_ylabel('Conditional correlation (%)')
ax.legend(loc='lower left',bbox_to_anchor=(0,1.02),ncol=3,frameon=False,fontsize=12)
save(fig,'retained_correlations_gray.pdf')

s=read('stagflation_diagnostics.csv')
fig,ax=plt.subplots(figsize=(10.4,4.4));fig.subplots_adjust(left=.10,right=.98,bottom=.12,top=.84)
for h,style,col in [(4,'-','.05'),(6,'--','.35'),(8,':','.6')]:
    b=[v for v in s if int(v['horizon'])==h and float(v['inflation_threshold'])==4]
    assert len(b)==182
    ax.plot(dates(b),100*a(b,'joint'),color=col,lw=1.8,ls=style,label=f'{h} quarters')
tidy(ax);ax.set_ylim(bottom=0);ax.set_ylabel('Joint probability (%)')
ax.legend(loc='lower left',bbox_to_anchor=(0,1.02),ncol=3,frameon=False)
save(fig,'stagflation_main_gray.pdf')
for kind,name in [('independence','stagflation_independence_JEDC.pdf'),('thresholds','stagflation_thresholds_JEDC.pdf')]:
    fig,axs=plt.subplots(3,1,figsize=(10.4,7.4),sharex=True)
    fig.subplots_adjust(left=.10,right=.98,bottom=.07,top=.90,hspace=.40)
    for ax,h in zip(axs,[4,6,8]):
        if kind=='independence':
            b=[v for v in s if int(v['horizon'])==h and float(v['inflation_threshold'])==4]
            ax.plot(dates(b),100*a(b,'joint'),color='.08',lw=1.6,label='Joint model')
            ax.plot(dates(b),100*a(b,'independent'),color='.45',lw=1.5,ls='--',label='Independent marginals')
        else:
            for threshold,style,col in [(3,'-','.08'),(4,'--','.35'),(5,':','.6')]:
                b=[v for v in s if int(v['horizon'])==h and float(v['inflation_threshold'])==threshold]
                ax.plot(dates(b),100*a(b,'joint'),color=col,lw=1.6,ls=style,label=f'Inflation above {threshold}%')
        tidy(ax);ax.set_ylim(bottom=0);ax.set_title(f'{h}-quarter horizon',loc='left',fontsize=12)
        ax.set_ylabel('Probability (%)')
    axs[0].legend(loc='lower left',bbox_to_anchor=(0,1.22),ncol=2 if kind=='independence' else 3,frameon=False,fontsize=12)
    save(fig,name)
(r/'Tables/retained_joint_risk_figure_sources.json').write_text(json.dumps({
 'engine':'Matplotlib','palette':'grayscale','fit_md5':hashlib.md5(fit.read_bytes()).hexdigest(),
 'estimated_parameters':22,'gamma_drivers':4,'states':'saved full-sample smoothed',
 'input_sha256':inputs,'source':str(data),'estimation_rerun':False},indent=2)+'\n')
print('Five retained-model joint-risk figures exported in grayscale.')

# Peak probabilities for each inflation threshold and forecast endpoint.
observations=read('stagflation_diagnostics.csv')
table=['\\begin{table}[htbp]\\centering', '\\caption{Retained-model stagflation probabilities at each 2022 peak}\\label{tab:JEDC_stagflation}', '\\begingroup\\small\\setstretch{1}', '\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}rrlrrrr@{}}\\toprule', 'Inflation & Endpoint & Peak survey & Joint & Product & Gap & MC s.e.\\\\', 'threshold (\\%) & (quarters) & quarter & (\\%) & (\\%) & (p.p.) & (p.p.)\\\\\\midrule']
for threshold in (3,4,5):
    for horizon in (4,6,8):
        peak=max((row for row in observations if row['date'].startswith('2022-')
                  and int(row['horizon'])==horizon and int(row['inflation_threshold'])==threshold),
                 key=lambda row:float(row['joint']))
        quarter=1+(int(peak['date'][5:7])-1)//3
        numbers=[f"{100*float(peak[col]):.2f}" for col in ('joint','independent','dependence_gap','gap_mc_se')]
        table.append(' & '.join([str(threshold),str(horizon),f'2022Q{quarter}']+numbers)+r'\\')
table+=['\\bottomrule\\end{tabular*}\\par\\smallskip', '\\begin{minipage}{\\linewidth}\\footnotesize', ' Each row selects the highest joint probability within the survey year 2022 for that threshold and endpoint. The event is year-on-year GDP-deflator inflation above the threshold and real GDP growth below zero. Product multiplies the same simulated marginals; gap is joint minus product. All entries use the retained four-driver estimate and 10,000 paired paths per date, conditional on full-sample smoothed states. MC s.e. is the Monte Carlo standard error of the gap, accounting for shared draws. It excludes parameter and state-estimation uncertainty and does not adjust for peak selection.', '\\end{minipage}\\endgroup\\end{table}']
(r/'Tables/retained_stagflation_summary.tex').write_text('\n'.join(table)+'\n')
