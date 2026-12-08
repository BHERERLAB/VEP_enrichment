#!/usr/bin/env bash
#SBATCH --job-name=vep_enrichment
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=vep_enrichment.log


set -euo pipefail
module load StdEnv/2023
module load nextflow
module load apptainer
module load bcftools

# Under SLURM, use the directory from which sbatch was submitted.
# PIPELINE_DIR allows an explicit override.
ROOT="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
PARAMS="${PARAMS:-${ROOT}/params.json}"
PROFILE="${PROFILE:-slurm,apptainer}"
WORK_DIR="${WORK_DIR:-${SLURM_SUBMIT_DIR:-$PWD}/work_vep_enrichment}"
RESUME="${RESUME:-true}"


# Change this path, or override it with an exported PYTHON_ENV.
# Set PYTHON_ENV="" to use the Python already on PATH.
PYTHON_ENV="${PYTHON_ENV-/lustre06/project/6072431/shared/virtualenv_python_3.14.2_gnomix}"

if [[ -n "$PYTHON_ENV" ]]; then
  [[ -f "$PYTHON_ENV/bin/activate" ]] || { echo "Missing Python environment: $PYTHON_ENV" >&2; exit 1; }
  source "$PYTHON_ENV/bin/activate"
fi

[[ -f "$PARAMS" ]] || { echo "Missing parameters: $PARAMS" >&2; exit 1; }
command -v nextflow >/dev/null || { echo 'Load Nextflow/Java first' >&2; exit 1; }
args=(run "$ROOT/main.nf" -params-file "$PARAMS" -profile "$PROFILE" -work-dir "$WORK_DIR" --python_env "$PYTHON_ENV")
args+=(-dump-hashes json)

case "$RESUME" in
  true) args+=(-resume);;
  false) ;;
  *) echo 'RESUME must be true or false' >&2; exit 1;;
esac


printf 'Launching: nextflow'
printf ' %q' "${args[@]}" "$@"
printf '\n'

exec nextflow "${args[@]}" "$@"
