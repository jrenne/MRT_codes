"""Six fitted distributions for the main paper, using retained frozen outputs."""
from pathlib import Path
import csv,hashlib,json,os,sys
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/"output"/".mplcache"))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
root=Path(__file__).resolve().parents[2];r=root/'output'
data=root/'data/derived/descriptives/densities'
fit=root/'estimates/retained/fit.rds'
assert hashlib.md5(fit.read_bytes()).hexdigest()=='bcefbc9ed535067dd46807950fabafb2'
def read(name):
    with (data/name).open() as f:return list(csv.DictReader(f))
curves=read('densities.csv');bins=read('histograms.csv')
def a(rows,key):return np.array([float(v[key]) for v in rows])
plt.rcdefaults()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.titlesize':13,
 'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.spines.bottom':False,'axes.unicode_minus':False,'pdf.fonttype':42})
fig,axs=plt.subplots(2,3,figsize=(10.4,6.0))
fig.subplots_adjust(left=.10,right=.99,bottom=.11,top=.88,hspace=.40,wspace=.28)
for row,(var,label) in enumerate([('deflator','GDP-deflator inflation'),('real_output','Real GDP growth')]):
    for col,year in enumerate([1985,2007,2017]):
        ax=axs[row,col];date=f'{year}-10-15'
        b=[v for v in bins if v['variable']==var and v['date']==date]
        d=[v for v in curves if v['variable']==var and v['date']==date]
        assert b and d
        ax.bar(a(b,'lower'),a(b,'density'),width=a(b,'upper')-a(b,'lower'),
               align='edge',color='.83',edgecolor='white',linewidth=.6)
        ax.plot(a(d,'x'),a(d,'mixture_density'),color='.35',ls=':',lw=1.7)
        ax.plot(a(d,'x'),a(d,'model_density'),color='.05',lw=1.5)
        ax.set_xlim(min(a(b,'lower'))-.3,max(a(b,'upper'))+.3);ax.set_ylim(bottom=0)
        ax.grid(axis='y',color='.89',lw=.55);ax.set_axisbelow(True);ax.tick_params(length=0)
        ax.yaxis.set_major_locator(MaxNLocator(4));ax.set_title(f'{year}Q4',fontweight='bold')
        if col==0:ax.set_ylabel(label+'\nDensity')
fig.supxlabel('Annual-average growth (%)',y=.02)
fig.legend(handles=[Patch(color='.83',label='SPF histogram'),Line2D([],[],color='.35',ls=':',lw=1.7,label='SPF Gaussian mixture'),
 Line2D([],[],color='.05',lw=1.5,label='Retained model')],ncol=3,loc='upper center',frameon=False,fontsize=12)
fig.savefig(r/'Figures_JEDC/retained_density_main.pdf',bbox_inches='tight',pad_inches=.1)
plt.close(fig)
(r/'Tables/main_density_figure_sources.json').write_text(json.dumps({
 'fit_md5':'bcefbc9ed535067dd46807950fabafb2','estimated_parameters':22,'gamma_drivers':4,
 'states':'saved full-sample smoothed','estimation_rerun':False,
 'input_sha256':{str((data/n).relative_to(root)):hashlib.sha256((data/n).read_bytes()).hexdigest() for n in ['densities.csv','histograms.csv','numerical_checks.csv']}},indent=2)+'\n')
print('Main-paper density figure drawn from the verified retained-model outputs.')
