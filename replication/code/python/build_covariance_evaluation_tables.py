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
    gain_file = ROOT / 'estimates/diagnostics/covariance_gains.csv'
    with gain_file.open() as handle:
        gains = list(csv.DictReader(handle))
    lines = [r'\begin{table}[htbp]', r'\centering',
        r'\caption{One-year covariance forecasts by component}',
        r'\label{tab:covariance_evaluation_scores}', r'', r'\small',
        r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrr@{}}', r'\toprule',
        r' & & \multicolumn{2}{c}{Covariance MSE} & \multicolumn{2}{c}{Gaussian loss} \\',
        r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}',
        r'Variances & Correlation & All & Excl.\ 2020 & All & Excl.\ 2020 \\', r'\midrule']
    for mean_source, title in [('MRT', 'Common survey-model means (preliminary fit)'), ('VAR', 'Common VAR means')]:
        lines.append(r'\multicolumn{6}{l}{\textit{' + title + r'}} \\')
        for model, variance, correlation in MODELS:
            values = []
            for metric in ['covariance_mse', 'qlike']:
                for group, n in [('all_windows', 71), ('exclude_2020', 64)]:
                    row = choose(scores, group=group, target_type='sum_quarterly_vintages', mean_source=mean_source, model=model)
                    assert int(row['n']) == n
                    digits = 1 if metric == "covariance_mse" else 2
                    values.append(f"{float(row[metric]):.{digits}f}")
            lines.append(' & '.join([variance, correlation, *values]) + r' \\')
        if mean_source == 'MRT':
            lines.append(r'\addlinespace')
    lines += r'''\bottomrule
\end{tabular*}
\par\medskip
\footnotesize\textit{Notes.} S denotes the survey-informed affine model and D the VAR--DCC-GARCH benchmark. Within each panel, we use the same mean forecasts to compute the realized forecast errors for all four combinations. Lower losses indicate better forecasts. The full sample contains 71 annual windows. Excluding windows that overlap 2020 leaves 64. Covariance MSE is in squared covariance units, with growth rates measured in percentage log points. The Gaussian loss is $\log|\mathbf H_Q|+\mathbf e_Q'\mathbf H_Q^{-1}\mathbf e_Q$. We calculate differences and percentage gains before rounding.

\end{table}'''.splitlines()
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / 'covariance_evaluation_scores.tex').write_text('\n'.join(lines)+'\n', encoding='ascii')

    lines = r'''\begin{table}[htbp]
\centering
\caption{Reductions in mean squared error for one-year covariance forecasts}
\label{tab:covariance_evaluation_gains}
\small
\setlength{\tabcolsep}{3pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lccc@{}}
\toprule
& \multicolumn{3}{c}{Common mean forecasts}\\
\cmidrule(lr){2-4}
& Survey model & Survey model & VAR \\
& (preliminary) & (final) & \\
\midrule
\multicolumn{4}{l}{\textit{A. Survey model relative to VAR--DCC-GARCH}} \\[0.25em]'''.splitlines()
    def comparison(label, component, period='excluding_2020'):
        cells = [label]
        for choice in ('preliminary', 'final', 'VAR'):
            row = choose(gains, common=choice, period=period, component=component)
            assert int(row['n']) == (71 if period == 'all' else 64)
            g, lo, hi = (float(row[k]) for k in ('gain','lower','upper'))
            cells.append(r'\multicell[c]{$%.1f$\\$[%.1f,\ %.1f]$}' % (g, lo, hi))
        return ' & '.join(cells) + r' \\[0.25em]'

    lines.append(comparison('All 71 windows','overall','all'))
    lines.append(comparison('64 windows excluding 2020','overall'))
    lines += r'''\midrule
\multicolumn{4}{l}{\textit{B. Contribution of each component in the 64 windows excluding 2020}} \\[0.25em]'''.splitlines()
    for label, component in [('Variances at DCC correlation', 'variances_D'),
                             ('Variances at survey-model correlation', 'variances_S'),
                             ('Correlation at DCC variances', 'correlation_D'),
                             ('Correlation at survey-model variances', 'correlation_S')]:
        lines.append(comparison(label, component))
    lines += r'''\bottomrule
\end{tabular*}
\par\medskip
\begin{minipage}{\linewidth}\footnotesize
\textit{Notes.} Each column uses the indicated means to compute forecast errors for all models. Panel A subtracts the survey model's covariance MSE from the benchmark's. Panel B replaces one benchmark component at a time with its survey-model counterpart, holding the other component at the indicated forecast. A positive entry favors the survey model or its component. Component gains need not sum to the overall gain. Brackets give pointwise 95\% confidence intervals for mean paired loss differences conditional on the fitted models. We use a Bartlett kernel with eight quarterly lags, preserving the calendar positions of missing and excluded origins. We compute differences before rounding.
\end{minipage}
\end{table}'''.splitlines()
    (TABLES / 'covariance_evaluation_gains.tex').write_text('\n'.join(lines)+'\n', encoding='ascii')

    files = [RESULTS / n for n in ['scores.csv', 'score_comparisons.csv', 'gain_contributions.csv', 'comparison.rds']]
    files += [gain_file, Path(__file__).resolve()] + [TABLES / n for n in ['covariance_evaluation_scores.tex', 'covariance_evaluation_gains.tex']]
    manifest = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (TABLES / 'covariance_evaluation_sources.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('Generated two appendix tables directly from the frozen evaluation outputs.')

if __name__ == '__main__':
    main()
