#!/usr/bin/env bash
# Runs the whole analysis in dependency order. Locations: DATA_DIR and OUT_DIR (environment or config.txt; defaults data/ and out/).
# Usage: bash run_all.sh            (all steps)
#        bash run_all.sh figures    (only the figure step, when all upstream outputs exist)
set -euo pipefail
cd "$(dirname "$0")/scripts"
run() { for s in "$@"; do echo "== $s"; case "$s" in *.py) python3 "$s" ;; *.R) Rscript "$s" ;; esac; done; }
if [ "${1:-all}" != "figures" ]; then
  run 00_metadata.py 00c_cohort_selection_check.py 02_cardiac_history.py 03_public_sample_tables.py 05_coverage_from_masks.py 10_rna_counts_chain.py 11_rna_counts_folded.py
  run 20_rna_de.R 20c_rna_coverage_masks.R 21_rna_downstream.R 22_rna_followup.R 23_rna_reference.R 24_rna_qcpass_set.R 27_rna_cad_coding.R \
      28_rna_influence.R 28b_bmi_sample_permutation.R 29c_coverage_from_masks.R 29d_scores_coupling_masks.R
  run 30_targeted_parse.py 31_targeted_sample_qc.py 32_targeted_limma.R 33c_targeted_efc_masks.R 34_lipid_coverage_masks.R 40_untargeted_parse.py 41c_untargeted_limma_masks.R
  run 63_untargeted_annotation_hmdb_lipidmaps.py 65_mse_lysophospholipid_fragments.py 79_reference_pseudobulk.R 94_export_figure_data.R \
      99b_reference_marker_scores.R 99_composition_from_snRNA_reference.R 64_lysophospholipid_structural_disease.R 66_lysophospholipid_genes.R \
      67_untargeted_normalisation_check.R 67b_raw_scale_then_log.R 68_untargeted_composition_adjustment.R 101_metabolome_smith_procedure.R
  run 70_sample_manifest.py 70b_supplementary_donor_table.py 80_replication_GSE263644.R 81_replication_categorical.R 82_combined_cohorts.R \
      90_photo_coverage_check.py 96_sensitivity_structural_disease.R 97_obese_vs_lean_like_for_like.R
fi
run 94b_export_supplementary_figure_data.R 95_make_figures.py 95b_make_supplementary_figures.py
