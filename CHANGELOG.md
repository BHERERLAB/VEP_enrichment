# Changelog

## 0.3.0 — 2026-12-08

- Select a previously downloaded, indexed ClinVar VCF through `clinvar_vcf`; no job-time downloads.
- Export `ClinVar`, `ClinVar_CLNSIG`, `ClinVar_CLNREVSTAT`, and `ClinVar_CLNDN` in transcript, variant, count and enrichment tables.
- Preserve raw textual annotations, including ampersands; keep cache-derived `CLIN_SIG` separate from custom ClinVar.
- Support Fisher `greater` and `two-sided` alternatives; report `depleted` only for two-sided tests.
- Preserve ambiguous gnomAD count annotations and skip only affected reference comparisons; exclude their missing p-values from BH correction.
- Merge chromosome tables into genomewide all-transcript, selected-transcript and selected-variant TSVs with one header and row-count summaries.
- Concatenate already sorted chromosome VCFs in header contig order without a genomewide sort; verify record counts.
- Correct the config override for genome VCF concatenation to 2 CPUs, 64 GB and 24 hours.
- Include bounded analysis retries, portable example parameters and launcher, output documentation and regression tests.
- Remove a redundant `first()` on the validation value channel.

The scientific test and FDR family definitions are unchanged. This release does
not claim to resolve the outstanding cache invalidation observed on Narval.
