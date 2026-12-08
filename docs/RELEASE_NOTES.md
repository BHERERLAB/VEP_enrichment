# Upgrading to 0.3.0

Replace `main.nf`, `nextflow.config`, `run_pipeline.sh`, and **both** Python scripts
in `bin/` together. Keep your real parameter JSON separately; do not overwrite it
with the portable template from this archive. Compare it with
`params.example.json` for newly documented settings.

New/updated choices:

- `clinvar_vcf`: local, indexed, assembly-compatible snapshot path or null.
- `alternative`: `greater` or `two-sided`; only two-sided output has `depleted`.
- `concatenate_genome`: controls the combined VCF; genomewide annotation TSVs are
  generated regardless of this flag.
- `vep_version`: choose the installed executable/cache release. The template's
  value 112 follows the supplied working configuration; change it when appropriate.
- `enable_loftee` and `enable_cadd`: template values are false to avoid requiring
  unavailable resources. Enable them in your real parameter file if already used.
- `python_env`, `analysis_container` and `vep_container`: configure for your site;
  no private filesystem paths are embedded in the release.

Custom ClinVar columns change the count/raw/final table schema. Regenerate export,
raw tests and final enrichment together; old intermediate TSV schemas are not
compatible with the current scripts. Added annotations do not themselves change
the Fisher test, allele counts or FDR definitions.

The high-resource genome concatenation process is configured for 2 CPUs, 64 GB,
24 h in both the workflow and config. A site override may change those requests.
This process streams the already sorted per-chromosome VCFs in contig order and
checks total record counts, avoiding the previous whole-genome sorting step.
Per-chromosome assembly still uses bcftools concat/sort.

Keep both the work directory and launch-directory cache if you want resume.
Changes to the shared Python script/settings may invalidate earlier tasks. No fix
for the unexplained Narval validation cache miss is claimed in this release.
The redundant validation `first()` warning was removed separately.

`params.json` is deliberately ignored by Git. The archive supplies a template for
convenience, but the version-controlled example is `params.example.json`. Review
staged files before committing; no reference databases, cohort inputs or generated
results belong in the source release.

No GitHub push is performed by preparing this archive. No license has been
selected on behalf of the project owner.
