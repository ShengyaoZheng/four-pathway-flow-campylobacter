#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
Rscript scripts/verify_main_tables.R outputs reproduced_tables
Rscript scripts/export_appendix_tables.R reproduced_tables
Rscript scripts/make_figures.R outputs reproduced_figures
Rscript scripts/run_quick_pipeline_check.R
if [ "${1:-}" = "--full-refit" ]; then
  Rscript scripts/run_main_models.R
  Rscript scripts/run_time_validation.R
  Rscript scripts/run_loso_validation.R
  Rscript scripts/run_joint_sensitivity.R
  Rscript scripts/compute_relative_importance.R refit_outputs refit_outputs
fi
