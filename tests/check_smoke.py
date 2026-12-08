#!/usr/bin/env python3
import csv
import gzip
import json
import sys
from pathlib import Path
from scipy.stats import false_discovery_control
root=Path(sys.argv[1])/"results"
def read(name):
    with gzip.open(name,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))
manifest=json.loads((root/"qc/groups.json").read_text())
assert manifest["selected_sample_count"]==2
assert len(manifest["groups"])==3
for ref in ["NFE","NFE_non_cancer"]:
    overall=read(root/f"enrichment/overall.{ref}.tsv.gz")
    clusters=read(root/f"enrichment/clusters.{ref}.tsv.gz")
    assert len(overall)==4 and len(clusters)==8
    assert all(x["AN"]=="4" for x in overall)
    assert all(x["AN"]=="2" for x in clusters)
    assert {x["population"] for x in clusters}=={"Cluster A","Cluster B"}
    assert all(x["AC"]=="3" for x in overall if x["POS"]=="10")
    assert all(x["test_status"]=="missing_reference_counts" for x in overall if x["POS"]=="30")
    tested=[x for x in clusters if x["test_status"]=="tested"]
    assert len(tested)==4
    expected=false_discovery_control([float(x["p_value"]) for x in tested])
    for x,q in zip(tested,expected):
        assert abs(float(x["q_across_populations"])-q)<1e-12
    for label in ["Cluster A","Cluster B"]:
        rows=[x for x in tested if x["population"]==label]
        expected=false_discovery_control([float(x["p_value"]) for x in rows])
        for x,q in zip(rows,expected):
            assert abs(float(x["q_within_population"])-q)<1e-12
    assert all(x["enriched"]=="False" for x in clusters if x["test_status"]!="tested")
for chrom in ["chr1","chr2"]:
    transcripts=read(root/f"tables/{chrom}.selected_transcripts.tsv.gz")
    assert len(transcripts)==4
    variants=read(root/f"tables/{chrom}.selected_variants.tsv.gz")
    assert len(variants)==2
print("PASS: cluster counts, missing reference alleles, transcript deduplication, global and within-cluster FDR")
# Check the additional genomewide products and merge accounting.
for kind, expected_rows in [('all_transcripts',8),('selected_transcripts',8),('selected_variants',4)]:
    table=root/f'tables/genomewide/genomewide.{kind}.tsv.gz'
    merged=read(table)
    assert len(merged)==expected_rows, (kind,len(merged))
    assert [r['CHROM'] for r in merged]==sorted([r['CHROM'] for r in merged])
    summary=json.loads(Path(str(table)+'.summary.json').read_text())
    assert summary['total_rows']==expected_rows
    assert summary['input_files']==2
    assert summary['gene_list_restricted']==(kind!='all_transcripts')
    assert all(r['ClinVar']=='NA' for r in merged)
import pysam
with pysam.VariantFile(root/'vcf/all.vep.vcf.gz') as v:
    keys=[(r.contig,r.pos,r.ref,r.alts[0]) for r in v]
assert len(keys)==4 and len(set(keys))==4
assert keys==sorted(keys)
print('PASS: genome VCF counts/order and all three genomewide TSV merges')
