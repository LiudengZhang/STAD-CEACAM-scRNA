#!/usr/bin/env bash
# Paths below refer to the upstream processing pipeline that produced the
# deposited intermediates; it is not part of this release's run path. This
# file is included as a record of how the input was produced; it is not
# called by _run_all_panels.sh or ./run.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_ENV="${STAD_R_ENV:-r_bayesprism}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "NMF, pinned: seed 42, method brunet, nrun 10, 1 BLAS thread"
echo "R environment: $R_ENV"
echo

case "${1:-verify}" in
    verify)
        conda run -n "$R_ENV" Rscript "$HERE/verify_nmf.R" "${2:-3}"
        ;;
    settings)
        conda run -n "$R_ENV" Rscript "$HERE/test_nrun.R" "${2:-inLN_1221}" 4
        ;;
    bitwise)
        conda run -n "$R_ENV" Rscript "$HERE/test_bitwise.R" "${2:-inLN_1221}" 4
        ;;
    full)
        echo "The scripts in scripts/ carry the original hard-coded paths and"
        echo "have not been repointed. Running the full sweep needs the config"
        echo "and input directory wired up first; see PROVENANCE.md."
        exit 2
        ;;
    *)
        echo "usage: run.sh [verify N | settings SAMPLE | bitwise SAMPLE | full]"
        exit 1
        ;;
esac
