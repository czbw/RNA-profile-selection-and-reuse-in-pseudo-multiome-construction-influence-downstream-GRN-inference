# Code organization

Scripts are grouped by dataset and analysis. Paths, imports, configuration defaults and run instructions use the same layout. Empty output directories are omitted; `scripts/prepare_outputs.py` creates the required directories.

The gene-detection script is under `analysis/activity/`. Adult scoring utilities shared by both constructions are under `adult/shared/`. Preprocessing inputs and derived files are stored outside `preprocessing/scripts/`.

The PBMC preflight and staging scripts refer to the supplied runners. Local defaults are derived from the repository location; cluster jobs require site-specific resource and environment settings.

Metacell counts are extracted from two unchanged SCENIC+ job logs supplied in the figure-input archive. Their per-cell-type counts match the recorded results. Numerical analysis settings, result identifiers and supplied result tables are unchanged.

Figures 1-5 and Supplementary Figures S1-S4 were rebuilt and matched the current submission visuals pixel for pixel. The graphical abstract also rebuilt successfully. Network-table schemas, AUCell vocabulary and cell identifiers, sampled pseudobulk means and matched-reuse assignment interfaces were checked against local outputs. Full network inference and cluster execution were not repeated.

## Source outputs and supplementary tables

Preserved outputs are supplied in the separate `source data` folder. Its manifest replaces
the figure-input manifest. `scripts/stage_source_data.py` copies these outputs into their
expected working paths. `scripts/curate_supplementary.py` assembles the numbered supplementary
CSV tables from the same files. These utilities stage and organize recorded outputs.

## Empirical null tests, 24 November 2026

The adult module tests use a two-sided sign-flip comparison for null A and upper-tail
comparisons for random-target null B and random-module null C. The null C percentile now
uses signed statistics. The primary module and CLP sensitivity checks were repeated with
the original pools, score matrices and seeds; all 18 p values were unchanged. Draw-level
statistics and the original random-gene pools are included in source data.
