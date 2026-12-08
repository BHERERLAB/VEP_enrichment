#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 ]] || { echo 'Usage: prepare_reference.sh input.vcf.gz reference.fa output.vcf.gz' >&2; exit 1; }
input=$1
fasta=$2
output=$3
[[ ! -e "$output" ]] || { echo "Output exists: $output" >&2; exit 1; }
# Select the desired source QC (for example, PASS) before this step if required.
# Preserve zero-AC and missing-count records: absence is not evidence of zero AC.
bcftools norm "$input" -f "$fasta" -c e -m -any -Ou |
  bcftools view -G -m2 -M2 -v snps,indels -Ou |
  bcftools sort -Oz -o "$output"
bcftools index "$output"
