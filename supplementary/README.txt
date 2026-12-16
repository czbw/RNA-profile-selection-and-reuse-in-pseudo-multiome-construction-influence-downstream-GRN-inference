AML-GRN supplementary materials

Supplementary Methods S1-S9 and Supplementary Results SR1-SR5:
supplementary_methods.pdf (editable source: supplementary_methods.tex)
Supplementary Figures S1-S4: Supplementary_Figures/supplementary_figures.pdf

Supplementary Data 1: published link and metacell network membership and target agreement.
Supplementary Data 2: random-gene controls and PBMC/BMMC native-pairing benchmarks.
Supplementary Data 3: matched-reuse counts, per-stratum multiplicity checks, activity and variance.
Supplementary Data 4: matched-reuse network agreement and pAML candidate nomination.
Supplementary Data 5: adult expression scores, maturity analyses and functional annotation.
Supplementary Data 6: pediatric activity decomposition, CLP sensitivity and patient omission.

Each data folder includes an Excel workbook with selected tables and CSV files containing
the detailed results. The CSV tables retain all tested results within the stated selection,
including nonsignificant findings. Source matrices and full analysis reports are supplied
separately in source data/.

table_index.csv gives the source files and selection rules for every curated table.
column_sources.csv identifies the original column or calculation for each output column.
curation_manifest.json records the same table metadata and checksums.

Oriented, centered module scores are primary. Unoriented centered scores are secondary.
The pooled cell-type display is raw, uncentered and unoriented. The Figure 5D sensitivity
removes maturity markers from regulon targets and keeps the maturity axes intact. The
earlier axis-target-exclusion analysis is separately labeled in maturity_axes_legacy.

Native-pairing networks are computational references. TF-gene correlation signs do not
establish activation or repression. Within-cell-type activity change does not imply a change
in regulatory edges. Empty cells denote missing or uncomputed values, not zero.

The tables are preserved from the supplied release, including its corrected adult null tests.
No network inference or statistical analysis was rerun for the structural reduction. The code package includes scripts/curate_supplementary.py to repeat the CSV assembly.

Source data and analysis code remain in the separate publication release. This revision
package contains the manuscript and supplementary materials, not a second analysis repository.
Supplementary Methods S9 describes reproduction resources.

The pAML construction is termed the reuse-minimized, randomized arm (randomized in figure labels).
Technical filenames and identifiers containing corrected, repair or T3_repair refer to this arm
and are retained to match the analysis inputs. Benchmark random-pairing comparators are separate.
