# Enrichment output column dictionary

Each row is one selected ALT allele × population × external reference. Overall
and cluster comparisons are published separately, as are NFE and NFE non-cancer.
These are allele-frequency comparisons using Fisher's exact test, not gene burden
or carrier-count tests. `NA` means missing or uncomputed, not zero. Booleans are
written as `True` or `False`.

The final enrichment schema is fixed except for `depleted`, which is present only
for `alternative=two-sided`. Annotation TSVs have additional configurable INFO and
VEP columns; those are described after the enrichment dictionary.

| Column | Description |
| --- | --- |
| `CHROM` | Chromosome/contig name carried from the VCF. |
| `POS` | One-based VCF position after normalization. |
| `ID` | VCF identifier; `.` when absent. |
| `REF` | Reference allele after normalization. |
| `ALT` | Single target alternate allele after multiallelic splitting. |
| `SYMBOL` | Distinct VEP gene symbols for this allele, sorted and joined with `;`. Can include neighboring genes. |
| `Consequence` | Distinct VEP consequence terms across annotations, sorted and joined with `;`. |
| `population_id` | `ALL` for the selected cohort, or a stable run-specific code such as `POP0001`. |
| `population` | Original population label; `ALL` for the selected cohort. |
| `sample_count` | Nominal number of selected individuals in that population, including those without calls at this site. |
| `AC` | Number of target ALT alleles called in this population. |
| `AN` | Total called alleles in this population; respects missing calls and haploid genotypes. |
| `AF` | Cohort/population ALT frequency calculated by fill-tags from its counts. |
| `NS` | Number of samples with called genotypes as reported by fill-tags for this population/site. |
| `gnomad_exomes_AC_nfe` | Raw/deduplicated NFE ALT count from the mapped VEP custom annotation. Ambiguous values remain text. |
| `gnomad_exomes_AN_nfe` | Raw/deduplicated NFE called-allele denominator. |
| `gnomad_exomes_non_cancer_AC_nfe` | Raw/deduplicated NFE non-cancer ALT count. |
| `gnomad_exomes_non_cancer_AN_nfe` | Raw/deduplicated NFE non-cancer called-allele denominator. |
| `ClinVar` | Matching record identifier(s) from the selected custom ClinVar VCF. |
| `ClinVar_CLNSIG` | Raw clinical significance annotation(s) from that snapshot. No consensus is inferred. |
| `ClinVar_CLNREVSTAT` | Raw review-status annotation(s) from that snapshot. |
| `ClinVar_CLNDN` | Raw condition/disease name annotation(s) from that snapshot. |
| `reference` | Reference for this test: `NFE` or `NFE_non_cancer`. |
| `reference_AC` | Parsed reference ALT count used for this comparison; NA if missing or ambiguous. |
| `reference_AN` | Parsed reference called-allele denominator; NA if missing or ambiguous. |
| `reference_AF` | `reference_AC / reference_AN` when defined. |
| `cohort_non_alt` | `AN − AC`, the non-target allele count in the first Fisher table row. |
| `reference_non_alt` | `reference_AN − reference_AC`, the second row's non-target count. |
| `test_status` | Whether the comparison was tested or why it was skipped; see below. |
| `OR` | Conditional maximum likelihood odds ratio; greater than 1 indicates higher cohort odds. Can be 0 or infinity. |
| `CI_low` | Lower bound of the exact, two-sided marginal OR confidence interval. |
| `CI_high` | Upper bound of the same interval; confidence is configurable, default 95%. |
| `p_value` | Fisher exact p-value using `greater` or `two-sided` as configured. |
| `q_within_population` | BH-adjusted p-value over all tested variants across chromosomes within this population and reference. |
| `q_across_populations` | BH-adjusted p-value across all variant × population tests in the cluster family for this reference. Overall rows use the separate overall family. |
| `q_value` | Adjustment selected for significance: combined cluster value by default; within-population value if requested. Overall always uses its own family. |
| `enriched` | True only when tested, q_value ≤ alpha, and OR > 1. |
| `depleted` | Two-sided runs only: True only when tested, q_value ≤ alpha, and OR < 1. |

`&` is retained in raw textual annotations. Repeated transcript-level ClinVar
values are deduplicated at variant level; distinct raw values are joined with `;`.
Custom ClinVar fields are always included and use NA when disabled or unmatched.
Consult the run settings to distinguish those situations.

## Test status values

| Status | Meaning |
| --- | --- |
| `tested` | A nondegenerate table with usable cohort and reference counts was tested. |
| `no_cohort_alleles` | Missing cohort AC/AN or AN=0. |
| `missing_reference_counts` | Missing reference AC or AN. Absence from the reference is not imputed as zero. |
| `insufficient_reference_AN` | Reference AN is below `min_reference_an`. |
| `uninformative_table` | No ALT alleles in either group, or no non-target alleles in either group. |
| `ambiguous_reference_counts` | Multiple/conflicting source values in either count needed by this reference comparison. |

Untestable rows have missing p/q/OR/CI values and false significance flags. They
remain in outputs but do not enter BH correction. Invalid scalar counts or AC>AN
raise an error rather than generating a statistical result.

## Annotation table columns

The first five columns are CHROM, POS, ID, REF and ALT. `info_cols` controls copied
VCF INFO fields. Default INFO columns are IMPUTED, MAF, AVG_CS, R2, AF, F_MISSING,
NS, AN, AC, AC_Hom, AC_Het and HWE. Metrics present in the source, such as R2,
are not re-estimated; absent requested INFO values become NA.

Transcript tables export available fields from the configured list:

| Field/group | Meaning |
| --- | --- |
| `SYMBOL`, `Gene`, `Feature` | Gene symbol, Ensembl gene ID and annotated transcript/feature ID. |
| `Consequence` | VEP consequence term(s) for that annotation, potentially joined by `&`. |
| `HGVSc`, `HGVSp` | VEP nucleotide and protein HGVS descriptions. |
| `CLIN_SIG` | Existing clinical significance from VEP's annotation sources/cache; distinct from custom ClinVar fields. |
| `SIFT`, `PolyPhen` | VEP prediction annotations when available. |
| `EUR_AF` | European frequency annotation exposed by the selected VEP sources. |
| `gnomADg_AF`, `gnomADg_NFE_AF` | VEP gnomAD genome frequency annotations. |
| `gnomADe_AF`, `gnomADe_NFE_AF` | VEP gnomAD exome frequency annotations. These are not the custom counts used for testing. |
| Four `gnomad_exomes_*` count fields | Custom reference counts described above; raw per-annotation values in transcript tables. |
| `PHENO` | VEP phenotype association annotation when available. |
| `LoF`, `LoF_filter`, `LoF_flags`, `LoF_info` | LoFTEE classification and supporting annotations. |
| `CANONICAL` | VEP canonical transcript indicator. |
| `CADD_PHRED`, `CADD_RAW` | CADD scores from the configured plugin/resources. |
| `Existing_variation` | Known variant identifiers reported by VEP. |
| `PUBMED` | Publication identifiers reported by VEP. |
| Four `ClinVar*` columns | Custom snapshot record, classification, review status and conditions, as above. |

Selected variant tables summarize gene/consequence values across annotations and
include `gnomad_ambiguous_count_fields`, a `;`-separated list of affected count
fields (NA if none). The selected VCF records the same fields in
`INFO/GNOMAD_AMBIGUOUS_COUNTS`. These are diagnostic indicators, not automatic
variant-exclusion flags.

All-transcript tables include every retained variant. Selected-transcript tables
include all annotations for variants matching any requested gene. Both can have
multiple rows per allele. Selected-variant tables have one row per allele.
Genomewide tables merge the corresponding chromosome tables without changing the
row unit or adding variants removed earlier in preprocessing.
