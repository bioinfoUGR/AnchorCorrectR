#!/usr/bin/env bash
# Full README refresh (shift, replicate_combat, ComBat_seq). Safe under nohup.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
LOG_DIR="${ROOT}/man/figures/readme"
mkdir -p "$LOG_DIR"
MASTER_LOG="${LOG_DIR}/readme_refresh_nohup.log"

exec > >(tee -a "$MASTER_LOG") 2>&1

echo "============================================================"
echo "README refresh started: $(date -Is)"
echo "ROOT=$ROOT"
echo "PID=$$"
echo "============================================================"

echo "[1/5] Installing package (devtools::install, no deps) ..."
Rscript -e 'devtools::install(upgrade = FALSE, quiet = TRUE, dependencies = FALSE)'
Rscript -e 'cat("Installed anchorCorrectR", as.character(packageVersion("anchorCorrectR")), "\n")'
Rscript -e 'stopifnot("replicate_combat" %in% eval(formals(anchorCorrectR::anchor_correct)$method)); stopifnot(!"combat" %in% eval(formals(anchorCorrectR::anchor_correct)$method))'

echo "[2/5] SEQC scenario comparison ..."
Rscript inst/scripts/readme_seqc_comparison.R

echo "[3/5] Strong-imbalance n-replicates sweep ..."
Rscript inst/scripts/readme_nanchors_strong.R

echo "[4/5] Retitle scenario MDS plots ..."
Rscript inst/scripts/readme_retitle_mds.R

echo "[5/5] Patch README.md from metrics CSVs ..."
Rscript inst/scripts/readme_patch_from_metrics.R

echo "============================================================"
echo "README refresh finished OK: $(date -Is)"
echo "Log: $MASTER_LOG"
echo "============================================================"
