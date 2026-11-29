"""Build the covariance appendix from frozen forecast-evaluation outputs."""
from pathlib import Path
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'estimates/covariance/annual_comparison_excluding_2020_20261128'
TABLES = ROOT / 'output/Tables'
MODELS = [
    ('DCC', 'D', 'D'),
    ('MRT_variances_DCC_correlation', 'S', 'D'),
    ('DCC_variances_MRT_correlation', 'D', 'S'),
    ('MRT', 'S', 'S'),
]

def load(name):
    with (RESULTS / name).open() as handle:
        return list(csv.DictReader(handle))

def choose(rows, **conditions):
    matches = [r for r in rows if all(r[k] == str(v) for k, v in conditions.items())]
    assert len(matches) == 1, (conditions, len(matches))
    return matches[0]

def main():
    scores = load('scores.csv')
    contrasts = load('score_comparisons.csv')
    lines = [r'\begin{table}[htbp]', r'\centering',
        r'\caption{\JEDCrev{One-year covariance forecasts: variance and correlation combinations}}',
        r'\label{tab:covariance_evaluation_scores}', r'\JEDCrev{', r'\small',
        r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrr@{}}', r'\toprule',
        r' & & \multicolumn{2}{c}{Covariance MSE} & \multicolumn{2}{c}{Gaussian loss} \\',
        r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}',
        r'Variances & Correlation & All & Excl.\ 2020 & All & Excl.\ 2020 \\', r'\midrule']
    for mean_source, title in [('MRT', 'Common survey-model means'), ('VAR', 'Common VAR means')]:
        lines.append(r'\multicolumn{6}{l}{\textit{' + title + r'}} \\')
        for model, variance, correlation in MODELS:
            values = []
            for metric in ['covariance_mse', 'qlike']:
                for group, n in [('all_windows', 71), ('exclude_2020', 64)]:
                    row = choose(scores, group=group, target_type='sum_quarterly_vintages', mean_source=mean_source, model=model)
                    assert int(row['n']) == n
                    values.append(f"{float(row[metric]):.3f}")
            lines.append(' & '.join([variance, correlation, *values]) + r' \\')
        if mean_source == 'MRT':
            lines.append(r'\addlinespace')
    lines += [r'\bottomrule', r'\end{tabular*}', r'\par\medskip',
        r'\footnotesize\textit{Notes}: S denotes the survey-informed affine model and D the VAR--DCC-GARCH benchmark. All four matrices use the same means within each panel. Lower losses indicate better forecasts. The full sample contains 71 annual windows; removing the seven windows whose targets overlap calendar 2020 leaves 64. Covariance MSE is in squared covariance units, with growth rates measured in percentage log points. The Gaussian loss is $\log|H_Q|+e_Q\,\!\textnormal{\ensuremath{\prime}}H_Q^{-1}e_Q$. See the text for the fixed mean forecasts and real-time vintage convention.',
        r'}', r'\end{table}', '']
    # Use ordinary math-prime notation in the final typeset note.
    lines[-4] = lines[-4].replace(r'e_Q\,\!\textnormal{\ensuremath{\prime}}', r"e_Q'")
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / 'covariance_evaluation_scores.tex').write_text('\n'.join(lines), encoding='ascii')

    labels = [
        ('total', 'Complete model relative to DCC'),
        ('correlation_at_DCC_variances', 'Correlation, holding DCC variances'),
        ('correlation_at_MRT_variances', 'Correlation, holding survey-model variances'),
        ('variances_at_DCC_correlation', 'Variances, holding DCC correlation'),
        ('variances_at_MRT_correlation', 'Variances, holding survey-model correlation'),
    ]
    lines = [r'\begin{table}[htbp]', r'\centering',
        r'\caption{\JEDCrev{Covariance-loss reductions excluding windows overlapping 2020}}',
        r'\label{tab:covariance_evaluation_gains}', r'\JEDCrev{', r'\small',
        r'\begin{tabularx}{\linewidth}{@{}Xrr@{}}', r'\toprule',
        r'Comparison & Common survey-model means & Common VAR means \\', r'\midrule']
    for comparison, label in labels:
        values = []
        for mean_source in ['MRT', 'VAR']:
            row = choose(contrasts, group='exclude_2020', target_type='sum_quarterly_vintages', mean_source=mean_source,
                         metric='covariance_reduced', comparison=comparison)
            gain, lower, upper = [float(row[k]) for k in ['gain_MRT', 'lower95', 'upper95']]
            assert lower < 0 < upper
            values.append(rf'\multicell[c]{{${gain:.3f}$\\$[{lower:.3f},\ {upper:.3f}]$}}')
        lines.append(' & '.join([label, *values]) + r' \\[0.4em]')
    lines += [r'\bottomrule', r'\end{tabularx}', r'\par\medskip',
        r'\footnotesize\textit{Notes}: Mean paired reductions in covariance squared error on the same 64 windows. Positive numbers favor the complete model or the component replacing its DCC counterpart. Brackets contain 95\% confidence intervals based on Bartlett HAC estimates with eight quarterly lags, preserving calendar gaps. These contributions hold the other component fixed and are not additive across rows.',
        r'}', r'\end{table}', '']
    (TABLES / 'covariance_evaluation_gains.tex').write_text('\n'.join(lines), encoding='ascii')
    files = [RESULTS / n for n in ['scores.csv', 'score_comparisons.csv', 'gain_contributions.csv', 'comparison.rds']]
    files += [Path(__file__).resolve()] + [TABLES / n for n in ['covariance_evaluation_scores.tex', 'covariance_evaluation_gains.tex']]
    manifest = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (TABLES / 'covariance_evaluation_sources.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('Generated two appendix tables directly from the frozen evaluation outputs.')

if __name__ == '__main__':
    main()
