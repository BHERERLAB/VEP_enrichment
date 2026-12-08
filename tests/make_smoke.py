#!/usr/bin/env python3
import argparse
import json
from pathlib import Path
import pysam

a=argparse.ArgumentParser()
a.add_argument("directory")
p=a.parse_args()
root=Path(p.directory).resolve()
if root.exists():
    raise SystemExit("Use a new directory")
root.mkdir(parents=True)
(root/"ref.fa").write_text(">chr1\n"+"A"*1000+"\n>chr2\n"+"A"*1000+"\n")
pysam.faidx(str(root/"ref.fa"))
header="""##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##INFO=<ID=AC,Number=A,Type=Integer,Description="Stale AC">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Stale AN">
##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|Consequence|SYMBOL|Gene|Feature|ALLELE_NUM|gnomad_exomes_AC_nfe|gnomad_exomes_AN_nfe|gnomad_exomes_non_cancer_AC_nfe|gnomad_exomes_non_cancer_AN_nfe">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE001\tSAMPLE002\tSAMPLE003
"""
def compress(name,text):
    src=root/name
    src.write_text(text)
    out=str(src)+".gz"
    pysam.tabix_compress(str(src),out,force=True)
    pysam.tabix_index(out,preset="vcf",csi=True,force=True)

for chrom in ["chr1","chr2"]:
    rows=[]
    for pos,alt,gene,gts in [
        (10,"C","GENE1",["0/1","1/1","0/0"]),
        (20,"G","GENE2",["0/0","0/0","0/1"]),
        (30,"T","GENE1",["0/1","0/0","0/0"])
    ]:
        annotation=f"{alt}|missense_variant|{gene}|ENSG1|ENST1|1" + ("|0|10000|0|9000" if pos != 30 else "||||")
        info=f"AC=99;AN=100;CSQ={annotation},{annotation.replace('ENST1','ENST2')}"
        rows.append(f"{chrom}\t{pos}\t.\tA\t{alt}\t.\tPASS\t{info}\tGT\t"+"\t".join(gts)+"\n")
    compress(f"input.{chrom}.vcf",header+"".join(rows))
(root/"samples.ids").write_text("SAMPLE001\nSAMPLE002\n")
(root/"populations.tsv").write_text("sample_id\tpopulation\nSAMPLE001\tCluster A\nSAMPLE002\tCluster B\nSAMPLE003\tExcluded\n")
(root/"genes.txt").write_text("GENE1\n")
(root/"regions.bed").write_text("chr1\t9\t30\nchr2\t9\t30\n")
params={
    "vcfs":str(root/"input.chr*.vcf.gz"),"fasta":str(root/"ref.fa"),
    "samples":str(root/"samples.ids"),
    "populations":str(root/"populations.tsv"),"genes":str(root/"genes.txt"),
    "bed":str(root/"regions.bed"),"outdir":str(root/"results"),
    "skip_vep":True,"enable_loftee":False,"enable_cadd":False,"window_size":20
}
(root/"params.json").write_text(json.dumps(params,indent=2)+"\n")
print(root)
