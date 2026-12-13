# Replication package

**Inflation and Growth Risk: Balancing the Scales with Surveys**  
Sarah Mouabbi, Jean-Paul Renne, and Adrien Tschopp

**13 December 2026.** The [paper](reference/main_Dec2026_JEDC.pdf) and
[Online Appendix](reference/main_Dec2026_OnlineAppendix_JEDC.pdf) use a single
quarterly model to infer joint forecast distributions at fixed horizons from
separate calendar-year survey densities. Estimation combines
GDP-deflator inflation, real GDP growth, and the means, variances, and third cumulants
of SPF density forecasts across calendar horizons 5Q–8Q. Calendar 4Q is used as
a diagnostic and enters neither estimation nor filtering.

The package is self-contained. All data are publicly available. See
[`DATA_SOURCES.md`](DATA_SOURCES.md) for providers and vintages.

## Start here

Use only the `replication/` directory. Run the commands below from this
directory with Python 3.10 or later.

```sh
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

The default run rebuilds 29 figures in `output/Figures_JEDC/` and nine
numerical tables in `output/Tables/` from the saved results. It checks each
table against its LaTeX source and verifies the four rows of the 4Q diagnostic
embedded in the Online Appendix. The two TikZ illustrations are in the
manuscript sources. After installation, this run works offline and requires
only Python.

| Goal | Command | Additional software |
|---|---|---|
| Verify all packaged inputs | `python3 reproduce.py --check` | Python standard library only |
| Rebuild both PDFs in `output/paper/` | `python3 reproduce.py --paper` | LaTeX with pdfLaTeX and BibTeX |
| Recompute results at the saved estimates | `python3 reproduce.py --recompute` | R and a C++ compiler |
| Recompute conditional standard errors | `python3 reproduce.py --inference` | R and a C++ compiler |
| Check the two alternative specifications | `python3 reproduce.py --variants` | R and a C++ compiler |
| Reproduce the supplementary diagnostics | `python3 reproduce.py --diagnostics` | R and a C++ compiler |
| Resume baseline estimation for up to 600 seconds of optimization | `python3 reproduce.py --estimate --seconds 600` | R and a C++ compiler |

The [figure and table inventory](reference/paper_inventory.json) maps paper
labels to source results. Figure paths are relative to `output/`. Each figure
has a checksum for the reference PDF and one for its decompressed drawing
stream, which excludes PDF timestamps. The [validation report](VALIDATION.json)
records the numerical checks and tolerances.

## Numerical replay and estimation

For the optional R commands, install R and a C++ compiler, then run
`Rscript install_R_packages.R` once. See [the tested environment](ENVIRONMENT.txt)
for package versions and example runtimes.

`--recompute` reruns filtering, smoothing, density inversion, joint-risk
simulation, local projections and covariance forecasting at the saved affine
parameters. It refits the VAR/DCC benchmark and repeats its annual simulation.
The evaluation retains the common mean forecasts used in the paper. Numerical
comparisons are in `output/recomputed/replay_checks.csv` and
`output/recomputed/benchmark_checks.csv`.

`--inference` recomputes conditional standard errors for both parameters and
standardized loadings. `--estimate` starts from the saved baseline parameters
and writes a new fit to `output/estimate/`. The time budget controls the search
duration and does not guarantee convergence. All commands leave the supplied
estimates intact. Before repeating a numerical run, move its previous output
directory. Logs for the baseline R commands are in `output/logs/`.

## Contents

| Folder | Contents |
|---|---|
| `code/` | R and C++ model routines, diagnostics and Python scripts for figures and tables |
| `data/` | Source vintages, survey fits and results used to draw the figures |
| `estimates/` | Saved fits, starting values, standard errors and reference results for numerical checks |
| `paper/` | Main text and Online Appendix LaTeX sources, bibliography files and numerical tables |
| `reference/` | Paper and Online Appendix PDFs and the figure and table inventory |
| `output/` | Generated figures, tables, logs and numerical results created on your machine |

## Alternative survey specifications (Online Appendix H)

Run `python3 reproduce.py --variants` with R installed to recompute the
objective and local optimality checks at each alternative estimate and
compare 712 fitted quantiles per specification with the archived values
(5th and 95th percentiles of 356 survey distributions). Move any previous
`output/moment_variants/` directory before repeating this check.

All three specifications use the same fixed persistence reported in
[`fixed_parameters.csv`](estimates/retained/fixed_parameters.csv).
In `estimates/moment_variants/estimation_summary.csv`, `screen` records the
default finite-difference test. Its step of 1e-5 crosses projection boundaries
in both alternatives. The separate `local_check` uses steps of 5e-7 and 1e-6
for two moments (maximum projected score 0.000341). For four moments,
three raw state updates are zero. All eight adjacent regions satisfy the
first-order conditions at steps of 2e-6 and 4e-6, with positive multipliers
and a maximum residual of 0.000156. Both local residuals are below 0.001.
These tests assess local optimality only.

To rerun the final search from the supplied warm starts, use the commands
below from the package root. The resulting candidates and objective comparisons
go to `output/refinement/`. Optimizer paths can differ across platforms.
The paper uses the saved estimates checked by `--variants`.

```sh
MRT_SURVEY_MOMENTS=2 Rscript --vanilla code/R/JEDC/refine_variant.R
MRT_SURVEY_MOMENTS=4 Rscript --vanilla code/R/JEDC/refine_variant.R
```

## Additional diagnostics in Online Appendices G, H and J

Run `python3 reproduce.py --diagnostics` to recreate the ten files in
`estimates/diagnostics/` and check them against the saved results. The command
runs the R programs in `code/diagnostics/` inside a separate working copy in
`output/diagnostics/`. Move this folder before another run. Checks use a
numerical tolerance of 1e-6 and write a summary to `verify.log` in that folder.

| Output | Calculation |
|---|---|
| `coverage.csv` | Available survey targets by variable and horizon |
| `audit_sensitivity.csv`, `audit_loadings.csv` | Standard errors accounting for sampling variation in the cycle penalties |
| `projections.csv` | Dates with at least one negative gamma update and the corresponding penalty (H.1) |
| `heldout.csv` | Median absolute errors for all three specifications at 4Q |
| `paired.csv` | Differences in median errors and paired bootstrap intervals (H.2 and H.4) |
| `means.csv`, `covariance_gains.csv` | Covariance losses and paired gains using three common mean forecasts (J.1 and J.2) |
| `variance_scores.csv` | Marginal variance losses and covariance MSE when replacing each variance separately (J.3) |
| `rolling.csv` | Sensitivity to historical correlations over 20, 40 and 60 quarters |

The diagnostic run recomputes 712 baseline quantiles at 5Q–8Q and all 4Q
quantiles at the three saved fits. Use `--variants` for the two alternative
fits at 5Q–8Q. The bootstrap uses the saved 5Q–8Q quantiles and the recomputed
4Q quantiles. It resamples calendar years in circular blocks with seed
20261212 and 29,999 draws for each block length from one to five. The tables
use two-year blocks, holding estimates and smoothed states fixed.

For variance and covariance evaluation, `preliminary` and `final` use the preliminary and
final survey-model estimates through 2006Q4. `VAR` uses the benchmark means
from the same training period. All three comparisons keep the covariance
forecasts fixed. The 64-window sample excludes forecast windows overlapping
2020. In the component comparisons, D and S identify the forecast held fixed
at the benchmark or survey-model value. Intervals use Bartlett HAC with eight
quarterly lags and preserve calendar gaps.

Table J.3 uses the preliminary means. In `variance_scores.csv`, the variance
target is the squared one-year forecast error using the same mean for both
models. The file reports MSE and the univariate Gaussian loss
`log(v) + e^2/v` for variance forecast `v` and forecast error `e`.
For `covariance_mse`, the alternative replaces the indicated variance or
both variances and retains the benchmark correlation. Gains subtract the
alternative loss from the benchmark loss. The column `share_2021_pct` gives
the share of the cumulative gain attributable to the four forecasts made
in 2021. The 49 windows in `before_2020` end by 2019Q4.

## Interpretation

Parameter inference is conditional on the fixed persistence, active boundary and measurement design.
Local projections use pointwise 68% and 90% intervals based on standard normal
critical values, conditional on the reconstructed outcomes. The Bartlett HAC
covariance estimator uses eight quarterly lags, preserves calendar gaps and
includes the factor n/(n-k). For the oil surprise, `--recompute` writes the
checks for 4, 8, 12 and 16 lags discussed in Online Appendix K.2 to
`output/recomputed/oil_news/hac_sensitivity.csv`.

Descriptive plots use smoothed
states; the covariance evaluation and LPs use filtered states.

The [MIT license](LICENSE) applies to the code. Third-party data retain their
providers' terms. [`MANIFEST.csv`](MANIFEST.csv) lists input checksums and
[`SOURCE_MAP.csv`](SOURCE_MAP.csv) records the source paths of imported files.
An [earlier archive](https://github.com/jrenne/MRT_codes/tree/9b6c48474daa8ec7702f10192d7445ed86f4e605/replication)
contains intermediate optimization files and figures from before the switch to normal critical values.
