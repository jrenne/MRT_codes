# Data and saved inputs

All data used in the paper are publicly available. No restricted-access dataset is required. The package includes frozen source
vintages and processed inputs for offline replication.

- **SPF distributions and point forecasts:** Federal Reserve Bank of Philadelphia,
  [US Survey of Professional Forecasters](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/survey-of-professional-forecasters). `data/US/updates/20261126/raw/` contains
  the frozen individual probability and point-forecast workbooks. Original
  earlier inputs are under `data/US/raw/`. The sample begins in 1981Q3, uses
  real-GNP forecasts before the 1992 switch to GDP, and ends in 2026Q4.
- **Realizations available at survey dates:** the Philadelphia Fed real-time
  [data workbooks](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/real-time-data-set-for-macroeconomists) `PQvQd.xlsx` and `ROUTPUTQvQd.xlsx` in the same frozen raw folder.
  The retained convention treats previously published growth rates as known;
  it does not substitute later-vintage realizations into a survey information set.
- **Survey smoothing:** `data/processed/survey.DATA.US.with.param.xlsx` is the
  historical smoothing cache. The audited update is
  `data/US/updates/20261126/survey_moments.rds`; adjacent CSV files document
  unchanged historical responses, new fits and vintage alignment. The original
  smoothing routines and update routine are included under `code/R/US/`.
- **Oil-market surprises:** [Känzig's public daily OPEC surprise series](https://www.diegokaenzig.com/research),
  `data/external/oilSupplyNewsShocks_2023M12.xlsx`, through December 2023.
  Survey exposure uses the SPF deadlines in
  `data/external/kanzig_lp_20261128/spf-release-dates.txt`.
- **Uncertainty proxy:** [Piffer–Podstawski's publicly released author update](https://sites.google.com/site/michelepiffereconomics/codes/gold-and-uncertainty), frozen on
  28 November 2026. The source manifest and original author instructions,
  selected-event database, gold-price workbook and instrument files are in
  `data/external/uncertainty_lp_20261128/`. Event selection and signs follow
  those files. The MATLAB source is supplied as provenance; numerical replay
  uses the included R implementation and needs no MATLAB installation.

No default or numerical replay step downloads data. Provider URLs and original
retrieval records are preserved in the accompanying source and audit files.

## Interpretation of saved files

`estimates/retained/fit.rds` is the published 22-parameter candidate, with MD5
`bcefbc9ed535067dd46807950fabafb2`. `estimates/covariance/training_fit.rds` is
the separately converged pre-2007 estimate of the same architecture. Other
saved historical models in `estimates/templates/` provide matrix dimensions
and the algebraic moment mapping; they are not used as the paper's estimates.

RDS objects retain historical provenance identifiers. The replay maps the
reference-file metadata to packaged paths in memory, preserving the original
saved estimates and their fingerprints. The release manifest verifies the
relocated source files; historical source-code checksums are retained as
provenance rather than treated as checksums of the adapted paths.

The data-quality adjustment multiplies measurement-error standard deviations
by three only for cumulants two and three of distributions whose stored outer
bounds were extended. The flag table is `data/derived/class_adjustment_audit.csv`.
No additional blanket relaxation of inflation third-cumulant errors is used.
