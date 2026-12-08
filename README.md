# VEP annotation and population variant enrichment

Version **0.3.0**. A Nextflow DSL2 pipeline for offline VEP annotation, cohort and
population allele counting, gene selection, and variant enrichment against
gnomAD exome NFE and NFE non-cancer reference counts.

Supports chromosome shards, including separate chrX PAR1, PAR2 and non-PAR inputs.
Files from the same chromosome are combined into one chromosome output. All shards
must contain the same sample IDs and disjoint variant records.

## Quick start

1. Install Nextflow >=25.10.0 with compatible Java, bcftools/htslib 1.21 or a
   compatible release with the `fill-tags` and `setGT` plugins, and Python >=3.11.
   The pinned dependencies must have wheels/build support for your Python version.
2. Create a Python environment and install dependencies on a machine with internet:

   ```bash
   python3 -m venv /path/to/venv
   source /path/to/venv/bin/activate
   pip install -r requirements.txt
   ```

3. Prepare an offline VEP executable/image, a matching cache release, an uncompressed
   reference FASTA with adjacent `.fai`, and the gnomAD custom VCF and its index.
   Downloads and image pulls must be completed before submitting offline jobs.
4. Copy `params.example.json` to `params.json` and replace every `/path/to/` path.
   `params.json` in the release archive is the same portable template. Configure
   `vep_version` to match the executable and cache; **112 is an example/default,
   not a requirement to use that release**. Set `vep_container` and
   `analysis_container` if using images.
5. Run locally, with all required executables available:

   ```bash
   nextflow run main.nf -params-file params.json -work-dir work_vep_enrichment -resume
   ```

For SLURM, load your site's Nextflow, Java, bcftools and optional Apptainer modules
before submission. Submit from the repository root:

```bash
export PYTHON_ENV=/path/to/venv
export PROFILE=slurm,apptainer   # Use slurm when not using container images.
sbatch --account=YOUR_ACCOUNT run_pipeline.sh
```

Set `account` in the parameter JSON for **worker** jobs; the `sbatch --account`
argument applies to the controller. The launcher accepts `PIPELINE_DIR`, `PARAMS`,
`PROFILE`, `WORK_DIR`, `RESUME=true|false`, and optional `PYTHON_ENV` environment
overrides. It activates a supplied virtualenv and forwards its path to workers.
When `PYTHON_ENV` is unset, `python_env` from the parameter file applies. An explicit
empty `PYTHON_ENV` selects the Python on PATH. Analysis images use their own Python.

The controller can run for three days by default; change its `#SBATCH --time` or
submission options for longer workflows. Worker requests are in `nextflow.config`
and the process definitions. Genome VCF concatenation requests **64 GB and 24 h**.
Analysis tasks receive at most two retries, then use `finish` so already running
tasks can complete. This retries any analysis failure and does not guarantee a
new compute node or repair filesystem errors.

## Workflow

1. Validate sample sets, FASTA/VCF contig compatibility and optional metadata.
2. Subset samples and optional BED intervals; mask partial and optionally poor
   genotypes; normalize and split multiallelic sites; retain SNPs and indels.
3. Recalculate overall and population allele counts; apply site QC and optional
   removal of variants with overall AC=0.
4. Discover occupied windows and annotate each with VEP offline. Drop genotypes
   after counting; check that VEP preserves input variant keys.
5. Merge annotated windows and chromosome shards; optionally write a genome VCF.
6. Export all annotations and optionally gene-selected variants/transcripts.
7. Run Fisher tests by chromosome; pool results across chromosomes for BH FDR.
8. Merge the three annotation table types into genomewide compressed TSVs.

`skip_vep=false` runs VEP (the default). `skip_vep=true` reuses already annotated,
normalized, biallelic input; it rejects multiallelic inputs or normalization changes
and cannot refresh ClinVar. It is used by the synthetic smoke test.

## Inputs and parameters

| Parameter | Description / default |
| --- | --- |
| `vcfs` | Required local VCF/BCF path or glob; quote globs in shell commands. |
| `fasta` | Required reference FASTA with adjacent `.fai`. |
| `samples` | Optional unique sample IDs, one per line; otherwise all samples. |
| `populations` | Optional TSV with exactly `sample_id` and `population` columns. |
| `bed` | Optional BED, zero-based start and exclusive end; applied before annotation. |
| `genes` | Optional exact, case-sensitive VEP SYMBOLs, one per line. No aliases resolved. |
| `outdir` | Output directory; default `results`. |
| `assembly` | `GRCh37` or `GRCh38`; default `GRCh38`. |
| `window_size` | Annotation window width; default 25,000,000 bp. |
| `vep_cache` / `vep_version` | Local cache directory and matching VEP/cache release. |
| `vep_flags` | Additional trusted VEP shell options, including the gnomAD custom annotation. |
| `clinvar_vcf` | Optional local ClinVar VCF snapshot with adjacent `.tbi`; default null. |
| `enable_loftee` / `enable_cadd` / `enable_context` | Config defaults true/true/false; portable example disables all three until resources are configured. |
| `loftee_flags` | Extra text appended to the LoF plugin specification; include a leading comma when needed. |
| `cadd_indels` | Optional CADD indel filename under the assembly-specific CADD directory. |
| `genotype_filter` | bcftools expression selecting genotypes to mask; default empty. |
| `site_filter` | bcftools expression selecting sites to retain after recounting; default empty. |
| `remove_zero_ac` | Drop variants absent from the whole selected cohort; default true. |
| `info_cols` | INFO fields exported to annotation TSVs; see config defaults. |
| `reference_csq_fields` | Mapping of four required logical gnomAD counts to CSQ field names. |
| `alternative` | `greater` (enrichment only, default) or `two-sided` (enrichment/depletion). |
| `alpha` / `confidence` | FDR threshold 0.05 / exact CI confidence level 0.95. |
| `min_reference_an` | Minimum reference called-allele denominator; default 1. |
| `cluster_fdr` | `global` (default) or `within_population`. |
| `concatenate_genome` | Write the additional combined VCF; default true. TSV merges run independently. |
| `python_env` | Optional virtualenv path for analysis workers outside containers. |
| `analysis_container` / `vep_container` | Optional local images providing each task's executables. |
| `account` | Optional SLURM worker allocation. |

Population example (actual tab characters):

```text
sample_id	population
SAMPLE001	Cluster_1
SAMPLE002	Cluster_1
SAMPLE003	Cluster_2
```

Every selected sample must have exactly one assignment when `populations` is
supplied. Rows for excluded samples are ignored. Labels are mapped to safe
`POP0001` INFO suffixes while original labels remain in the TSVs. `ALL` is reserved
for the selected cohort. Example metadata files contain synthetic IDs only.

BED, VCF and FASTA names/builds must agree; preprocessing does not convert `chr1`
to `1` or lift over coordinates. VEP itself accepts common chromosome naming
conventions. Hard-called `GT` is required: dosages are not converted to counts.
Partially missing genotypes become fully missing. Haploid calls retain their
ploidy; correct sex chromosome ploidy must already be present in the input.
Other ALT alleles become non-target alleles during splitting. AN counts called
alleles, not twice the nominal sample count. Source quality metrics such as R2
are carried through, not recomputed for a sample subset.

A gene match selects the **variant** when any annotation SYMBOL matches. All its
transcript annotations are then exported, including those for other genes. No
pathogenicity or coding-consequence filter is implicit. Without a gene list,
selected tables contain all retained variants.

## gnomAD reference counts

The exporter requires these four CSQ fields (names can be mapped in config):

- `gnomad_exomes_AC_nfe`, `gnomad_exomes_AN_nfe`
- `gnomad_exomes_non_cancer_AC_nfe`, `gnomad_exomes_non_cancer_AN_nfe`

`--af_gnomade` alone does not supply them. The example uses a custom gnomAD v2
GRCh38-lifted VCF with `AC_nfe`, `AN_nfe`, `non_cancer_AC_nfe` and
`non_cancer_AN_nfe`. Supply your own compatible reference and verify its build,
field names, version and callability. There is no automatic gnomAD download.

`vep_flags` is trusted shell text. Reference paths used only inside it must be
visible inside your VEP container: explicitly bind their parent directory if
needed. The example uses an absolute placeholder path for this reason.

Identical values repeated across transcripts are deduplicated. Ambiguous numeric
counts such as `9&1545` or conflicting scalar values are retained as raw text;
only the affected reference comparison is skipped with
`test_status=ambiguous_reference_counts`, missing p/q values and false significance
flags. The variant remains annotated and exported. Textual `&` in consequence,
rsID or ClinVar fields is valid and is preserved. Missing reference annotation is
never converted to AC=0.

## Offline ClinVar snapshots

Download the matching assembly's ClinVar VCF **and its `.tbi` index** before
submitting a job. Keep each snapshot in its own dated directory:

```text
references/ClinVar/GRCh38/20261129/clinvar_20261129.vcf.gz
references/ClinVar/GRCh38/20261129/clinvar_20261129.vcf.gz.tbi
```

Set, for example:

```json
"clinvar_vcf": "/path/to/references/ClinVar/GRCh38/20261129/clinvar_20261129.vcf.gz"
```

The date above illustrates a filename convention; it does not assert availability
of that snapshot. Select another downloaded version by changing the path. Set null
to disable custom ClinVar. The pipeline stages both files and adds an exact-match
VEP custom annotation with short name `ClinVar`, exporting `CLNSIG`, `CLNREVSTAT`
and `CLNDN`. URL inputs are rejected for this option; compute jobs do not download
ClinVar. Verify assembly and header fields before production.

The custom columns are `ClinVar`, `ClinVar_CLNSIG`, `ClinVar_CLNREVSTAT` and
`ClinVar_CLNDN`. They are included in transcript, variant, count and final
enrichment TSVs. `NA` means no annotation, or that custom ClinVar was disabled;
inspect `resolved_settings.json` to distinguish these. Transcript rows preserve
raw values; variant rows deduplicate identical values and join distinct raw
values with `;`, without selecting a consensus classification. Existing cache
`CLIN_SIG` is a separate annotation and need not agree with the chosen snapshot.
ClinVar does not affect enrichment statistics or automatically filter variants.

## Statistical interpretation

Each variant/population is compared independently with each external reference:

| Group | Target ALT | Non-target called alleles |
| --- | --- | --- |
| Cohort/population | AC | AN − AC |
| gnomAD reference | reference_AC | reference_AN − reference_AC |

The test is **Fisher's exact test on allele counts**, not a carrier test or a
gene burden test. Populations are compared with gnomAD, not with the remainder of
the cohort. `greater` tests for increased cohort allele frequency; `two-sided`
tests for either direction. OR uses the conditional maximum likelihood estimate.
Confidence intervals are exact, two-sided marginal intervals for both test modes;
no pseudocount is added. An OR can be infinite when reference AC=0.

BH correction pools testable variants across chromosomes, separately for each
reference and for overall versus cluster analyses. `q_within_population` corrects
within each population; `q_across_populations` pools all variant × cluster tests.
`q_value` uses the latter by default, or the within-population value when
`cluster_fdr=within_population`. Overall results always use their own cohort family.

- `enriched=True`: tested, q_value ≤ alpha and OR > 1.
- `depleted=True`: tested, q_value ≤ alpha and OR < 1; this column exists only
  for `alternative=two-sided`.
- False flags also include untestable variants; inspect `test_status`.

Missing/unusable counts and degenerate tables have no p/q value and do not enter
BH correction. Confidence intervals are not adjusted for multiple testing and
are not an additional significance requirement. NFE and NFE non-cancer overlap
and are sensitivity comparisons, not independent replications.

Ancestry, relatedness, sequencing QC, representation and shared callability affect
interpretation. Exome reference comparisons are particularly limited outside
callable exome regions in WGS data. Consider a justified shared-callability BED.
The test does not model relatedness or imputation uncertainty. With
`remove_zero_ac=true`, variants absent from the entire selected cohort are removed
before testing; a two-sided run therefore does not test every possible depleted
or cohort-absent variant.

## Outputs

All paths below are relative to `outdir`; TSVs are gzip-compressed.

| Path | Contents |
| --- | --- |
| `qc/` | Selected sample IDs, group mapping, cleaned optional files and validation metadata. |
| `counts/*.counts.vcf.gz` | Selected genotypes and recalculated overall/population counts, plus indexes. |
| `logs/*.vep.log` | VEP window diagnostics. |
| `vcf/chromosomes/*.vep.vcf.gz` | One sites-only annotated VCF per chromosome, plus indexes. |
| `vcf/all.vep.vcf.gz` | Optional combined annotated VCF and index. |
| `selected/*.selected.vcf.gz` | Gene-selected annotated chromosome VCFs and indexes. |
| `tables/*.all_transcripts.tsv.gz` | All VEP annotation rows for all retained variants. |
| `tables/*.selected_transcripts.tsv.gz` | All annotation rows for gene-selected variants. |
| `tables/*.selected_variants.tsv.gz` | One row per selected variant. |
| `tables/*.counts_for_tests.tsv.gz` | One selected variant × population per row before reference tests. |
| `tables/genomewide/genomewide.all_transcripts.tsv.gz` | Merged all-annotation tables, unrestricted by gene list. |
| `tables/genomewide/genomewide.selected_transcripts.tsv.gz` | Merged selected annotation tables. |
| `tables/genomewide/genomewide.selected_variants.tsv.gz` | Merged selected variants. |
| `tables/genomewide/*.summary.json` | Merge row counts and input files. |
| `enrichment/overall.NFE.tsv.gz` | Selected cohort versus gnomAD NFE. |
| `enrichment/overall.NFE_non_cancer.tsv.gz` | Selected cohort versus NFE non-cancer. |
| `enrichment/clusters.NFE.tsv.gz` | All population comparisons versus NFE. |
| `enrichment/clusters.NFE_non_cancer.tsv.gz` | All population comparisons versus NFE non-cancer. |
| `enrichment/enrichment.summary.json` | Family sizes, test-status counts, significant counts and statistical settings. |
| `resolved_settings.json` | Resolved run parameters, including chosen ClinVar path. |
| `execution_report.html`, `execution_timeline.html`, `execution_trace.tsv` | Nextflow run reports. |

“Genomewide” means all configured inputs **after preprocessing and BED/site/sample
filters**; it does not restore excluded variants. Genomewide tables contain one
header, ordered by chromosome filename (numeric, X, Y, MT), preserving rows within
each input. The merge checks matching headers and records row counts.

Cluster files are emitted with headers only when no population file is supplied.
Annotation rows can include non-transcript features such as regulatory features;
`Feature` identifies the annotated feature. See
[docs/OUTPUT_COLUMNS.md](docs/OUTPUT_COLUMNS.md) for the enrichment column dictionary.
The raw per-chromosome test TSVs remain in Nextflow work directories, while the
final adjusted tables are published under `enrichment/`.

## Plugins and container layout

Expected cache layout for optional plugins:

```text
vep_cache/
  homo_sapiens/
  Plugins/
  loftee_GRCh38/              # or GRCh37
  loftee_db_GRCh38/           # or GRCh37
  CADD_GRCh38/                # or GRCh37
```

LoFTEE uses the assembly-specific ancestor FASTA, conservation database and,
for GRCh38, GERP bigWig. CADD uses `whole_genome_SNVs.tsv.gz` and the configured
indel file. The cache, plugins and image must match your installed resources.
Inputs explicitly passed to processes are staged; resources referenced only in
extra shell flags may require explicit Apptainer bind paths in a site config.

## Standalone exporter

```bash
python3 bin/vcf_to_tsv.py -i annotated.vcf.gz -o annotations.tsv.gz \
  --info-cols AF,AC,AN,NS,AC_Hom,AC_Het,HWE
```

Requires VEP CSQ with its Format header. Multiallelic CSQ requires `ALLELE_NUM`.
INFO Number=A/R is handled according to the VCF header; other vector values are
preserved without guessing allele specificity. The standalone exporter copies
requested default VEP fields; custom reference-field renaming belongs to the
pipeline exporter. Pipeline annotation schemas should be consistent across shards
because the genomewide merge requires identical headers.

## Validation and resume

```bash
python3 -m py_compile bin/*.py tests/*.py
python3 -m unittest discover -s tests -p 'test_*.py' -v
bash tests/run_smoke.sh /absolute/path/new-smoke-directory
```

The smoke run requires Nextflow and real bcftools/plugins; it uses synthetic,
preannotated input (`skip_vep=true`). Check [VALIDATION.md](VALIDATION.md) for what
was actually run for this release. Then test a small real region with VEP,
plugins and your chosen reference snapshots before scaling up.

Keep the launch directory's Nextflow cache and the work directory to resume.
Changing bundled Python scripts or `resolved_settings.json` can invalidate many
stages because these are shared process inputs. This release retains that design;
the observed Narval cache invalidation issue remains unresolved. Do not edit files
while a run using them is active. Failed or cancelled tasks may need to rerun.
`OSError: [Errno 5]` while importing from CVMFS is a filesystem read failure;
retries may help transient failures, but persistent cases need site support.

## Preparing a GitHub commit

Extract the release archive into a working checkout and inspect the diff. Keep
actual cohort paths and metadata in the ignored `params.json`; commit
`params.example.json`, source, tests and documentation. `.gitignore` excludes local
settings, work directories, results and common reference/data files. Review any
previously tracked files separately: adding ignore rules does not untrack them.
The archive includes no cohort data, images or reference databases. No license
is assigned by this release; choose an appropriate license before distribution
if required by your project.

## Attribution and documentation

The chromosome-window approach and cache layout were inspired by the
[CERC VEP pipeline](https://github.com/CERC-Genomic-Medicine/vep_pipeline).
The Nextflow orchestration and enrichment implementation are custom; the TSV
exporter adapts Justin Pelletier's supplied script. Reference data and third-party
software have their own attribution and distribution requirements.

- [VEP custom annotation](https://www.ensembl.org/info/docs/tools/vep/script/vep_custom.html)
- [ClinVar downloads](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/)
- [bcftools manual](https://www.htslib.org/doc/bcftools.html)
- [Nextflow caching and resume](https://docs.seqera.io/nextflow/cache-and-resume)
- [SciPy Fisher exact test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.fisher_exact.html)
- [SciPy conditional odds ratio](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.contingency.odds_ratio.html)
