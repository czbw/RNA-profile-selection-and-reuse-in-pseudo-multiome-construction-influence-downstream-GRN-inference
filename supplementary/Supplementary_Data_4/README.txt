Supplementary Data 4. Network agreement and pAML nomination

CSV tables contain the detailed results. The Excel workbook presents selected tables for reading.
The table index identifies source files and selection rules. Source files are preserved under source data/.
source_row refers to the original CSV record, including its header. Blank values are missing or not computed, not zero.
No network inference or statistical tests were rerun during curation. All selections retain nonsignificant results.

Tables:
randomized_random_intercept_fits.csv - Centered random-intercept coefficients underlying SR4 and Supplementary Figure S4; randomized arm.
randomized_random_intercept_selection.csv - Cross-vocabulary random-intercept selection underlying the 26-eRegulon comparison in SR4/S4.
matched_reuse_networks.csv - Absolute agreement with the native network (Figure 3B and Supplementary Figure S3).
paml_reuse.csv - pAML RNA reuse using sample-plus-barcode identities (Figure 4).
paml_network_counts.csv - Published link and randomized-arm network sizes (Figure 4).
corrected_nomination.csv - All shared candidates and the three further cumulative nomination criteria (Figure 4).
corrected_paired_tests.csv - pAML patient-cell-type units and longitudinal statistical results.
corrected_mixed_models.csv - Earlier stage-random-slope models with random-intercept fallback; not the centered random-intercept analysis in SR4 and Supplementary Figure S4.
corrected_paired_units.csv - pAML patient-cell-type units and longitudinal statistical results.
corrected_calibration.csv - Recalibration output: centered random-intercept and paired-Wilcoxon diagnostics; E1_random_intercept supports Supplementary Figure S4B.
published_link_nomination.csv - All shared candidates and the three further cumulative nomination criteria (Figure 4).
published_link_paired_tests.csv - pAML patient-cell-type units and longitudinal statistical results.
published_link_mixed_models.csv - Earlier stage-random-slope models with random-intercept fallback; not the centered random-intercept analysis in SR4 and Supplementary Figure S4.
published_link_paired_units.csv - pAML patient-cell-type units and longitudinal statistical results.
published_link_calibration.csv - Recalibration output: centered random-intercept and paired-Wilcoxon diagnostics; E1_random_intercept supports Supplementary Figure S4B.
nomination_counts.csv - Cumulative candidate counts (Figure 4).
paml_stratum_census.csv - pAML eligible RNA and ATAC counts by patient, stage and cell-type.
paml_stratum_assignment.csv - pAML eligible RNA and ATAC counts by patient, stage and cell-type.

Definitions

Shared signed eRegulon identity is the first nomination criterion. The three further
criteria are consistent longitudinal direction, malignant-versus-healthy selectivity and
cell-type agreement. nomination_counts applies these four criteria cumulatively.
pAML reuse counts distinguish RNA profiles by sample and barcode, not barcode alone.
The older source field named distinct_donors refers to RNA profiles, not clinical donors.

In nomination tables, direction records the sign of the malignant-minus-healthy
difference in longitudinal change. Its source labels are not the pediatric module
orientations, which are provided in Supplementary Data 5/module_membership.csv.
