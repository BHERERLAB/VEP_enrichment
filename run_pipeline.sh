#!/usr/bin/env bash
#SBATCH --job-name=vep_enrichment
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=3-00:00:00
#SBATCH --output=vep_enrichment.%j.log

set -euo pipefail

# With sbatch, submit from the repository root or export PIPELINE_DIR.
ROOT="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
PARAMS="${PARAMS:-${ROOT}/params.json}"
PROFILE="${PROFILE:-slurm}"
WORK_DIR="${WORK_DIR:-${ROOT}/work_vep_enrichment}"
RESUME="${RESUME:-true}"

# Load site modules before submission. If PYTHON_ENV is unset, use the
# python_env parameter (or the Python on PATH). An explicit empty value
# overrides python_env and selects the Python on PATH.
if [[ -n "${PYTHON_ENV:-}" ]]; then
    [[ -f "$PYTHON_ENV/bin/activate" ]] || { echo "Missing Python environment: $PYTHON_ENV" >&2; exit 1; }
    source "$PYTHON_ENV/bin/activate"
fi
[[ -f "$PARAMS" ]] || { echo "Missing parameters: $PARAMS" >&2; exit 1; }
command -v nextflow >/dev/null || { echo 'Load Nextflow/Java first' >&2; exit 1; }

args=(run "$ROOT/main.nf" -params-file "$PARAMS" -profile "$PROFILE" -work-dir "$WORK_DIR")
if [[ ${PYTHON_ENV+x} ]]; then
    args+=(--python_env "$PYTHON_ENV")
fi
case "$RESUME" in
    true) args+=(-resume);;
    false) ;;
    *) echo 'RESUME must be true or false' >&2; exit 1;;
esac

# Keep the launch directory (and its Nextflow cache) consistent.
cd "$ROOT"
exec nextflow "${args[@]}" "$@"
