# Release validation — 0.3.0

Checks performed on 2026-12-08 in a Linux test environment:

| Check | Result |
| --- | --- |
| Python syntax compilation, all packaged scripts/tests | Passed |
| Bash syntax, launcher and smoke runner | Passed |
| JSON parsing, both parameter templates | Passed |
| Enrichment dictionary covers every final output column | Passed |
| Nextflow configuration parsing | Passed |
| Regression tests with real bcftools/plugins | 26 passed, none skipped |
| Synthetic local Nextflow workflow | Passed, 22 tasks |
| Overall/population AC/AN, missing reference counts, duplicate transcript handling | Passed |
| Global and within-population BH correction against SciPy | Passed |
| Genome VCF record count, unique keys and ordering | Passed |
| All three genomewide annotation TSVs and merge row-count summaries | Passed |

Software used: Nextflow 25.10.0, Java 21, Python 3.12,
bcftools/htslib 1.21, pysam 0.23.3, SciPy 1.17.0, NumPy 2.5.5.
Python direct dependencies are pinned in requirements.txt; it is not a complete
platform lockfile. bcftools was built locally with its real fill-tags/setGT
plugins for this test.

The regression suite includes reference count ambiguity, textual ampersands,
ClinVar field preservation and missing annotations, standalone multiallelic
export, both Fisher alternatives, conditional depletion columns, FDR scopes,
INFO cardinality, stale count-header cleanup, contig validation and virtualenv
forwarding through the launcher. Test fixtures use synthetic IDs only.

The synthetic workflow used preannotated data with `skip_vep=true`, two
chromosomes, two windows per chromosome, sample/BED/gene selection and two
populations. It generated four selected variants, eight selected annotation rows,
all four enrichment tables, the combined VCF and the three merged TSVs.
Local resource overrides reduced worker requests for this tiny fixture; the
production 64 GB/24 h genome-concatenation request was not stress-tested.

## Remaining site validation

- Real VEP execution and cache release compatibility, including the current
  ClinVar snapshot and gnomAD custom annotations.
- LoFTEE, CADD and CONTEXT resources and output on the installed images.
- Apptainer bind paths for resources embedded in additional `vep_flags`.
- SLURM submission and production-scale runtime, memory and filesystem behavior
  on Narval, including its Python 3.14.2 environment.
- The previously observed validation cache miss. No root cause or fix is claimed.

Run a small real region on your target setup and inspect its CSQ header and
ClinVar/count columns before a production rerun. The release validation does not
replace that site-specific check.

Reproduce the checks using the commands in README.md. The smoke directory must
not already exist, and real Nextflow, bcftools/plugins and the Python dependencies
must be available on PATH. Internet is not required by the synthetic analysis
once tools are installed and Nextflow is ready to run offline.
