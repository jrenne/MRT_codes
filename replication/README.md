# Replication package

**Inflation and Growth Risk: Balancing the Scales with Surveys**  
Sarah Mouabbi, Jean-Paul Renne, and Adrien Tschopp

This package reproduces the paper and its Online Appendix. The model combines
GDP-deflator inflation, real GDP growth, and the means, variances, and asymmetry
of SPF density forecasts across calendar horizons 5Q–8Q. Calendar 4Q is used as
a diagnostic and enters neither estimation nor filtering.

All data used in the paper are publicly available from the original providers
or the authors' public replication files. No restricted-access data are required. Source links are listed in [`DATA_SOURCES.md`](DATA_SOURCES.md).

## Start here

Use Python 3.10 or later. From this folder:

```sh
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

The default run regenerates all numerical figure and table assets from the
saved estimates and numerical outputs. Results go to `output/`. It requires no
downloads, API keys, R installation, or parameter estimation. Analytical tables
and the two TikZ illustrations are supplied as LaTeX sources.

```sh
python3 reproduce.py --check       # Verify all packaged input checksums
python3 reproduce.py --paper       # Also compile the paper and Online Appendix
```

`--paper` requires a LaTeX installation with the packages used in `paper/`.
`reference/paper_inventory.json` maps every figure and table to its paper label.
Table sources are compared with the manuscript on every default run.

## Numerical replay and estimation

Install R 4.5.1 and a C++ compiler with RcppEigen support, then run:

```sh
Rscript install_R_packages.R
python3 reproduce.py --recompute
python3 reproduce.py --inference
python3 reproduce.py --estimate --seconds 600
```

`--recompute` reruns filtering, smoothing, density inversion, joint-risk
simulation, local projections and covariance forecasts at the saved affine
parameters. It also refits the VAR/DCC benchmark and reproduces its annual
simulation, checking against the frozen outputs. The evaluation retains the
published common mean forecasts. `--inference` recomputes conditional parameter
standard errors. `--estimate` resumes estimation from the saved parameters in a separate output
folder; an optimization budget is not a convergence guarantee. Published
estimates are never overwritten. Archive a numerical replay's output folder
before running that replay again. Numerical-run logs are in `output/logs/`.

## Contents

| Folder | Contents |
|---|---|
| `code/` | Numerical R/C++ routines and publication scripts; relative paths only |
| `data/` | Frozen raw inputs, survey caches and validated descriptive exports |
| `estimates/` | Model estimates, standard errors, forecast evaluation and external-news applications |
| `paper/` | Manuscript, appendix, bibliography and analytical LaTeX sources |
| `reference/` | Published figures, PDFs and the figure/table inventory |
| `output/` | Generated files; not part of the immutable inputs |

The two- and four-moment variants in Online Appendix H are exploratory and do
not pass the convergence checks. Parameter inference is
conditional on the fixed persistence, active boundary and measurement design.
LP bands condition on reconstructed cumulants. Descriptive plots use smoothed
states; the covariance evaluation and LPs use filtered states.

See `DATA_SOURCES.md` for data provenance and `ENVIRONMENT.txt` for tested
versions and runtimes. The MIT license applies to the code; third-party data
retain their original providers' terms. `MANIFEST.csv` records input checksums
and `SOURCE_MAP.csv` records source-file provenance for auditing.
