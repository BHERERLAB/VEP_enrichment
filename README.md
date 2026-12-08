# VEP annotation and population variant enrichment

**Version 1.0** — Nextflow pipeline for offline VEP annotation, optional sample/BED/gene selection, population allele counts, and enrichment against gnomAD exome NFE and NFE non-cancer.

Choose **1** to install a new setup or **2** to reuse the CERC setup on Narval. Then follow the shared ClinVar and run instructions below. No databases are downloaded during pipeline jobs.

## 1. First-time users: install VEP and its cache

### Install the software

You need Nextflow >=25.10.0 and compatible Java, Python >=3.11, bcftools/htslib with the `fill-tags` and `setGT` plugins, and samtools for FASTA indexing. The release was tested with bcftools 1.21. Install the Python dependencies:

```bash
python3 -m venv /path/to/venv
source /path/to/venv/bin/activate
pip install -r requirements.txt
```

Install VEP on a machine with internet access. Follow the [official prerequisites and installation guide](https://www.ensembl.org/info/docs/tools/vep/script/vep_download.html) for Perl modules and build dependencies. This example uses **release 112**, matching the pipeline template; another supported release can be used if its executable and cache match.

```bash
# Choose absolute directories for the software and reference data.
VEP_SOFTWARE=/path/to/software/ensembl-vep
VEP_CACHE=/path/to/references/vep_cache

git clone --branch release/112 https://github.com/Ensembl/ensembl-vep.git "$VEP_SOFTWARE"
cd "$VEP_SOFTWARE"
perl INSTALL.pl --AUTO ac --SPECIES homo_sapiens --ASSEMBLY GRCh38 \
  --CACHE_VERSION 112 --CACHEDIR "$VEP_CACHE" --NO_UPDATE
mkdir -p "$VEP_CACHE/Plugins"
export PATH="$VEP_SOFTWARE:$PATH"
vep --help
```

The installer downloads the human cache into `vep_cache/homo_sapiens/112_GRCh38/`. Make VEP available on worker nodes as well. See the [cache documentation](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html) for manual downloads and other assemblies.

Use the **same reference FASTA as your VCFs**, uncompressed and indexed:

```bash
samtools faidx /path/to/reference/hg38.fa
```

Set `vep_cache`, `vep_version`, `assembly` and `fasta` in your parameter file. For this host installation, leave `vep_container` null. Alternatively, use a compatible local VEP image containing both VEP and bcftools.

### Add reference annotations

Enrichment also requires an indexed custom gnomAD VCF with `AC_nfe`, `AN_nfe`, `non_cancer_AC_nfe` and `non_cancer_AN_nfe`. The example parameters use gnomAD v2.1.1 exomes lifted to GRCh38. Replace the custom VCF path inside `vep_flags` with your local reference path; VEP frequency flags alone do not provide the required counts.

Keep `enable_loftee`, `enable_cadd` and `enable_context` false until their plugins and reference resources are installed. The pipeline expects assembly-specific `loftee_*`, `loftee_db_*` and `CADD_*` directories under `vep_cache`, plus `Plugins/`. See [VEP plugins](https://www.ensembl.org/info/docs/tools/vep/script/vep_plugins.html) and the resource paths in `main.nf` before enabling them.

Continue with the ClinVar download below if you want an independent ClinVar snapshot.

## 2. CERC users on Narval: reuse the existing setup

**Use the shared VEP image and cache; no VEP/cache installation is needed.** These paths come from the working CERC configuration; confirm access and the installed release before running:

```json
{
  "vep_cache": "/path/to/vep_cache",
  "vep_container": "/path/to/vep.sif",
  "vep_version": 112,
  "assembly": "GRCh38",
  "skip_vep": false
}
```

Merge these settings into your parameter file. Retain the working gnomAD custom annotation in `vep_flags`; its reference is under:

```text
vep_cache/gnomad_v2_GRCh38/gnomad.exomes.r2.1.1.sites.liftover_grch38.PASS.noVEP.vcf.gz
```

Here `vep_cache/` is the staged cache directory inside the task. Enable LoFTEE/CADD if you want those annotations and the shared resources are available. You still need a Python environment with `requirements.txt` for analysis tasks.

To update ClinVar, download a new snapshot as described below and change **only `clinvar_vcf`** in your parameters. The VEP cache itself does not need to be rebuilt. Download from a login/transfer node with internet access, or download elsewhere and transfer the files: **Narval compute nodes cannot access the internet.**

## Download or update ClinVar before submitting

Use the directory matching your assembly:

- **GRCh38:** [release files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/) · [weekly files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/)
- **GRCh37:** [release files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/) · [weekly files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/weekly/)

Open the listing, choose the newest **dated** `clinvar_YYYYMMDD.vcf.gz` you want, and download its matching `.tbi`. Check the weekly listing if you want a more recent update. Keep each version in a separate writable directory; do not overwrite a snapshot used by an active run.

```bash
# Replace YYYYMMDD with a release date actually listed at the chosen URL.
CLINVAR_RELEASE=YYYYMMDD
CLINVAR_BASE=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38
# For a file listed only under weekly/, use CLINVAR_BASE=.../vcf_GRCh38/weekly
CLINVAR_DIR="$HOME/scratch/reference_databases/ClinVar/GRCh38/$CLINVAR_RELEASE"
mkdir -p "$CLINVAR_DIR"

curl -fL "$CLINVAR_BASE/clinvar_${CLINVAR_RELEASE}.vcf.gz" \
  -o "$CLINVAR_DIR/clinvar_${CLINVAR_RELEASE}.vcf.gz"
curl -fL "$CLINVAR_BASE/clinvar_${CLINVAR_RELEASE}.vcf.gz.tbi" \
  -o "$CLINVAR_DIR/clinvar_${CLINVAR_RELEASE}.vcf.gz.tbi"
```

For a non-Narval installation, replace the destination with your reference directory. Then set the **absolute VCF path** in `params.json`:

```json
"clinvar_vcf": "/absolute/path/ClinVar/GRCh38/YYYYMMDD/clinvar_YYYYMMDD.vcf.gz"
```

Keep the index next to the VCF with exactly the `.vcf.gz.tbi` suffix. Select an older downloaded version by changing the path; set null to disable custom ClinVar. Keep `skip_vep=false` to annotate with the selected snapshot.

Exports retain `ClinVar`, `ClinVar_CLNSIG`, `ClinVar_CLNREVSTAT` and `ClinVar_CLNDN`. These are separate from cache-derived `CLIN_SIG`; they do not alter the enrichment test. See [VEP custom annotations](https://www.ensembl.org/info/docs/tools/vep/script/vep_custom.html) for the annotation mechanism.

## Configure and run

From the pipeline repository:

```bash
cp params.example.json params.json   # Only when creating a new configuration.
# Edit params.json before running.
```

Set `vcfs` (file/glob), `fasta`, reference paths and `outdir`. Optional inputs are `samples` (one ID per line), `genes` (one exact VEP SYMBOL per line), `bed` (zero-based BED), and `populations` (tab-separated `sample_id` and `population` columns). Every selected sample must have one population assignment when that file is supplied.

All VCF shards must contain the same sample IDs and disjoint records. Separate chrX PAR1/PAR2/non-PAR files are supported and combined by chromosome. VCF/FASTA/BED names and assemblies must agree; preprocessing does not lift over coordinates or convert chromosome prefixes.

**Local run:**

```bash
nextflow run main.nf -params-file params.json -work-dir work_vep_enrichment -resume
```

**Narval/SLURM run**, from the repository root, using [run_pipeline.sh](run_pipeline.sh):

```bash
# Optional: override the launcher's default Python environment.
# export PYTHON_ENV=/absolute/path/to/your/python_environment
sbatch --account=YOUR_ACCOUNT run_pipeline.sh
```

The launcher below loads the Narval modules, requests 1 CPU/4 GB/24 hours for the controller, and enables `-resume` and JSON cache-hash diagnostics. Worker resources are configured separately by Nextflow. Its Python environment path is site-specific; override it if needed. Submit from the repository root or set `PIPELINE_DIR`. `PARAMS`, `PROFILE`, `WORK_DIR` and `RESUME` can also be overridden through exported environment variables.

<details>
<summary>Narval launcher: run_pipeline.sh</summary>

```bash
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
PYTHON_ENV="${PYTHON_ENV-/path/to/virtualenv_python_3.14.2_gnomix}"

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
```

</details>

Set `account` in `params.json` for worker jobs as well. `PYTHON_ENV` activates the environment on the controller and analysis workers; use an environment with pysam/SciPy installed. Extra resource paths inside `vep_flags` must be visible inside the container. Genome VCF concatenation requests **64 GB and 24 hours**.

## Results and interpretation

| Output under `outdir` | Contents |
| --- | --- |
| `qc/`, `counts/`, `logs/` | Validation metadata, genotype VCFs with recalculated counts, VEP logs. |
| `vcf/chromosomes/`, `vcf/all.vep.vcf.gz` | Annotated sites-only VCFs; combined genome VCF is optional. |
| `selected/`, `tables/` | Gene-selected VCFs and per-chromosome variant/transcript/count TSVs. |
| `tables/genomewide/genomewide.*.tsv.gz` | Merged `all_transcripts`, `selected_transcripts`, and `selected_variants`, with row-count summaries. |
| `enrichment/overall.NFE*.tsv.gz` | Selected cohort versus NFE and NFE non-cancer. |
| `enrichment/clusters.NFE*.tsv.gz` | Population comparisons against those references. |
| `enrichment/enrichment.summary.json` | Test settings, family sizes and significant counts. |

“All transcripts” includes all variants retained after preprocessing; “selected” applies the optional gene list. A gene match retains all annotation rows for that variant. Without a gene list, all retained variants are selected. Column details: [docs/OUTPUT_COLUMNS.md](docs/OUTPUT_COLUMNS.md).

Fisher's exact test compares `[[AC, AN−AC], [reference_AC, reference_AN−reference_AC]]`. Set `alternative` to `greater` for enrichment only or `two-sided` for enrichment/depletion. BH correction pools chromosomes, separately by reference and overall/cluster family; `cluster_fdr=global` additionally pools cluster comparisons. Significant rows have `q_value <= alpha`: OR > 1 gives `enriched=True`, and OR < 1 gives `depleted=True` in two-sided runs. OR intervals are exact, two-sided and unadjusted.

Missing or ambiguous gnomAD counts (e.g. `9&1545`) skip the affected comparison and are excluded from FDR; variants remain exported. Textual ampersands are preserved. These allele-count tests do not model relatedness or imputation uncertainty; consider ancestry, shared exome callability and input QC. With `remove_zero_ac=true`, cohort-absent variants are removed before testing.

## Checks and reproducibility

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
bash tests/run_smoke.sh /absolute/path/new-smoke-directory
```

See [VALIDATION.md](VALIDATION.md) for completed checks and [CHANGELOG.md](CHANGELOG.md) for changes. Test a small real region with your VEP/cache/ClinVar setup before scaling up. Retain `resolved_settings.json`, reference versions, the work directory and the launch directory's Nextflow cache. Shared script/settings changes can invalidate cached tasks; the previously observed Narval resume issue remains unresolved.

The workflow draws inspiration from the [CERC VEP pipeline](https://github.com/CERC-Genomic-Medicine/vep_pipeline); the TSV exporter adapts Justin Pelletier's supplied script. Keep real paths and cohort settings in the ignored `params.json`, and publish the portable `params.example.json`.
