#!/bin/bash
# verifyR_spotcheck_mac.sh
# Spot check of the R statistics with the full number of iterations
# (n_boot = n_perm = 5000) for ONE outcome, coef_lowvif_x1react (Fig 2,
# Table 2), run from the data repository folder (portable layout).
# Then compares every R output file with the shipped ROutput.
#
# Run on the Mac that produced the shipped ROutput (parallel, ncpus =
# detectCores() - 1 = 7, L'Ecuyer-CMRG streams): with the same core count
# and package versions the bootstrap/permutation results should match
# exactly. Expected run time ~11 h (the original run took 11 h).
#
# Reads : <dataRoot> (default: dataForUpload on the lab server; read only)
# Writes: <outRoot>  (default: ~/Downloads/fulltest_mac); never the server.
#
# Usage (from anywhere):
#   bash dataUploadPrep/verifyR_spotcheck_mac.sh [dataRoot] [outRoot]
#   e.g. caffeinate -i bash dataUploadPrep/verifyR_spotcheck_mac.sh   # keep the Mac awake
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
DATA="${1:-/Volumes/Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV5_norm_reg_fixedBadPerson/NormByTMFast/dataForUpload}"
OUT="${2:-$HOME/Downloads/fulltest_mac}"
CASE="coef_lowvif_x1react"
NBOOT=5000

[ -d "$DATA/NormByTMFast" ] || { echo "dataRoot not found: $DATA/NormByTMFast"; exit 1; }
case "$OUT" in /Volumes/*) echo "outRoot must be a local folder, not on the server: $OUT"; exit 1;; esac
if [ -e "$OUT/NormByTMFast" ]; then
  echo "$OUT/NormByTMFast already exists: choose an empty outRoot (nothing is overwritten)."; exit 1
fi
mkdir -p "$OUT"

# portable config, kept outside the repo (the repo's config/paths.json is not touched)
CFG="$OUT/paths.json"
cat > "$CFG" <<EOF
{ "layout": "portable", "dataRoot": "$DATA", "outputRoot": "$OUT",
  "labToolsRoot": "", "rscript": "Rscript", "legacyServerRoot": "", "rLocalMirror": "" }
EOF

echo "repo   : $REPO"
echo "data   : $DATA (read only)"
echo "output : $OUT"
echo "case   : $CASE, n_boot = n_perm = $NBOOT"
echo "start  : $(date)"
SECONDS=0
# With <outRoot>/NormByTMFast absent, Step14 reads RInput straight from dataRoot
# and writes ROutput under outRoot.
Rscript -e "rPass <- 'custom'; dataToComputeList <- '$CASE'; n_boot <- $NBOOT; \
  cat('R', R.version.string, '| detectCores =', parallel::detectCores(), '\n'); \
  source('$REPO/+emgAnalysis/RCode/Step14_logR2wayMixedAnovaOutput.r')" \
  --args --config="$CFG" 2>&1 | tee "$OUT/spotcheck_R.log"
echo "R finished: $(date) ($((SECONDS/3600)) h $(((SECONDS%3600)/60)) min)"

Rscript "$REPO/dataUploadPrep/verifyR_compareROutput.R" \
  "$DATA/NormByTMFast/anova_RmBiasTMBase_Adaptation6_30/regbeta/$CASE/ResultGeneratedData/ROutput" \
  "$OUT/NormByTMFast/anova_RmBiasTMBase_Adaptation6_30/regbeta/$CASE/ResultGeneratedData/ROutput" \
  "$OUT/spotcheck_comparison.csv" 2>&1 | tee -a "$OUT/spotcheck_R.log"
