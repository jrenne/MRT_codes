"""Publication table and provenance from the frozen uncertainty LP experiment."""
from pathlib import Path
import csv
import hashlib
import json

root = Path(__file__).resolve().parents[2]
revision = root / 'output'
source = root / 'estimates/uncertainty_news'
with (source/'event_dominance.csv').open() as f:
    events = list(csv.DictReader(f))[:4]
labels = ['11 September attacks','Pfizer--BioNTech vaccine','Brexit referendum result','Lehman/AIG']
assert [r['assigned_survey'] for r in events]==['2001Q4','2020Q4','2016Q3','2008Q4']
lines = [r'\begin{table}[H]',r'\centering',
 r'\caption{\JEDCrev{Dominant events in the uncertainty proxy}}',r'\label{tab:piffer_dominant_events}',
 r'\begingroup\small\ifJEDCchanges\color{red}\fi',r'\setlength{\tabcolsep}{4pt}',
 r'\begin{tabular}{lcccc}',r'\hline',r'Event & Event date & SPF origin & Gold return & Share \\',
 r' & & & (\%) & (\%) \\',r'\hline']
for label,row in zip(labels,events):
    lines.append(f"{label} & {row['date']} & {row['assigned_survey']} & "
                 f"{100*float(row['gold_return']):.2f} & {100*float(row['event_energy_share']):.1f}"+r' \\')
total = 100*sum(float(row['event_energy_share']) for row in events)
lines += [r'\hline',f'Total & & & & {total:.1f}'+r' \\',r'\hline',r'\end{tabular}',
 r'\endgroup',r'\par\medskip',r'\begin{minipage}{\textwidth}\footnotesize',
 r'\JEDCrev{Events ranked by absolute gold return among the 25 nonzero exposures in the baseline projection sample. Share is the fraction of the sum of squared selected-event returns; each active event here maps to a distinct SPF exposure. The negative vaccine return is retained as supplied by the authors. Event dates and the availability of the post-event fixing determine the first exposed survey. The four events jointly account for 87.8\% of squared proxy exposures.}',
 r'\end{minipage}',r'\end{table}']
(revision/'Tables/piffer_lp_dominant_events.tex').write_text('\n'.join(lines)+'\n')
inputs = ['lp_responses_68_90.csv','sample_summary.csv','event_dominance.csv',
 'selected_events_with_spf_assignment.csv','leave_event_out_summary.csv',
 'leave_event_out_68_90.csv','numerical_checks.csv','independent_regression_checks.csv']
manifest = {'experiment':str(source),'estimation_rerun':False,
 'input_sha256':{n:hashlib.sha256((source/n).read_bytes()).hexdigest() for n in inputs},
 'confidence_levels':[0.68,0.90],
 'inference':'pointwise Student-t, calendar Bartlett HAC8, n/(n-k); fixed reconstructed cumulants',
 'scripts':['code/python/export_piffer_lp_figures.R',
            'code/python/build_piffer_lp_assets.py']}
(revision/'Tables/piffer_lp_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Dominant-event table and frozen-result provenance written.')
