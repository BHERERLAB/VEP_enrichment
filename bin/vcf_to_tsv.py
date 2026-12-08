#!/usr/bin/env python3
"""All-transcript VEP exporter, adapted from Justin's supplied script."""
import argparse
import csv
import gzip
import re
from urllib.parse import unquote
from functools import lru_cache
import pysam

# Fields actually supplied by VEP; derived fields must not be required in CSQ.
CLINVAR_FIELDS = ["ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN"]
CLINVAR_EXPORT_FIELDS = CLINVAR_FIELDS + ["ClinVar_stars"]

# Aggregate germline review status, not pathogenicity or somatic review status.
# https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
CLINVAR_REVIEW_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided multiple submitters no conflicts": 2,
    "criteria provided single submitter": 1,
    "criteria provided conflicting classifications": 1,
    "criteria provided conflicting interpretations": 1,  # Older snapshots.
    "no assertion criteria provided": 0,
    "no assertion provided": 0,  # Older snapshots.
    "no classification provided": 0,
    "no classification for the individual variant": 0,
    "no classification for the single variant": 0,
}


@lru_cache(maxsize=4096)
def clinvar_stars(review_status):
    """Return 0..4 as text, or NA for missing/unknown/disagreeing statuses.

    VEP may replace commas with ampersands inside a single status. Parse complete
    known phrases after normalizing separators; never pick the highest rating
    from multiple source statuses. Raw CLNREVSTAT is left untouched.
    """
    if review_status is None:
        return "NA"
    remaining = re.sub(r"[\s_,;&]+", " ", unquote(str(review_status)).lower()).strip()
    scores = set()
    phrases = sorted(CLINVAR_REVIEW_STARS, key=len, reverse=True)
    while remaining:
        phrase = next((p for p in phrases
                       if remaining == p or remaining.startswith(p + " ")), None)
        if phrase is None:
            return "NA"
        scores.add(CLINVAR_REVIEW_STARS[phrase])
        remaining = remaining[len(phrase):].strip()
    return str(next(iter(scores))) if len(scores) == 1 else "NA"


VEP_FIELDS = [
    "SYMBOL","Gene","Feature","Consequence","HGVSp","HGVSc","CLIN_SIG","SIFT","PolyPhen",
    "EUR_AF","gnomADg_AF","gnomADg_NFE_AF","gnomADe_AF","gnomADe_NFE_AF",
    "gnomad_exomes_AN_nfe","gnomad_exomes_AC_nfe","gnomad_exomes_non_cancer_AN_nfe",
    "gnomad_exomes_non_cancer_AC_nfe","PHENO","LoF","LoF_filter","LoF_flags","LoF_info",
    "CANONICAL","CADD_PHRED","CADD_RAW","Existing_variation","PUBMED"
] + CLINVAR_EXPORT_FIELDS
REFERENCE_FIELDS = {x for x in VEP_FIELDS if x.startswith("gnomad_exomes_")}

def render(value):
    if value is None:
        return "NA"
    if isinstance(value,bool):
        return "1" if value else "0"
    if isinstance(value,(tuple,list)):
        return ",".join(render(x) for x in value)
    return str(value)

def format_info(record,key,allele_index_0):
    if key not in record.info:
        return "NA"
    value = record.info[key]
    number = record.header.info[key].number
    if isinstance(value,(tuple,list)):
        if number == "A":
            return render(value[allele_index_0]) if allele_index_0 < len(value) else "NA"
        if number == "R":
            index = allele_index_0 + 1
            return render(value[index]) if index < len(value) else "NA"
        # Number=., G or a fixed vector must not be guessed to be allele-specific.
    return render(value)

def annotations(record,keys,allele_index_1):
    alts = record.alts or []
    if len(alts)>1 and "ALLELE_NUM" not in keys:
        raise ValueError("Multiallelic CSQ requires ALLELE_NUM; rerun VEP --allele_number")
    result = []
    for raw in record.info.get("CSQ",()):
        values = raw.split("|")
        if len(values)>len(keys):
            raise ValueError("CSQ has more values than fields in its header")
        ann = dict(zip(keys,values+[""]*(len(keys)-len(values))))
        if "ALLELE_NUM" in keys:
            number = ann.get("ALLELE_NUM","")
            if number and not number.isdigit():
                raise ValueError("Invalid VEP ALLELE_NUM")
            if not number:
                if len(alts)>1:
                    raise ValueError("Missing ALLELE_NUM in multiallelic CSQ")
            elif int(number) != allele_index_1:
                continue
        result.append(ann)
    return result or [{}]

def write_transcripts(writer,record,index,anns,info_cols,vep_cols):
    base = [record.contig,record.pos,record.id or ".",record.ref,record.alts[index-1]]
    for ann in anns:
        row = base+[format_info(record,key,index-1) for key in info_cols]
        for field in vep_cols:
            row.append(clinvar_stars(ann.get("ClinVar_CLNREVSTAT"))
                       if field == "ClinVar_stars" else (ann.get(field) or "NA"))
        writer.writerow(row)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i","--in-vcf",required=True)
    parser.add_argument("-o","--out",required=True)
    parser.add_argument("--info-cols",default="AF,AC,AN,NS,AC_Hom,AC_Het,HWE")
    args=parser.parse_args()
    info=list(dict.fromkeys(x.strip() for x in args.info_cols.split(",") if x.strip()))
    opener=gzip.open if args.out.endswith(".gz") else open
    with pysam.VariantFile(args.in_vcf) as v, opener(args.out,"wt") as f:
        if "CSQ" not in v.header.info or "Format:" not in v.header.info["CSQ"].description:
            raise ValueError("Missing VEP CSQ Format header")
        keys=v.header.info["CSQ"].description.split("Format:",1)[1].strip().strip('"').split("|")
        vep=[x for x in VEP_FIELDS if x in keys or x in REFERENCE_FIELDS or x in CLINVAR_EXPORT_FIELDS]
        # Avoid duplicate field names if the caller requested a reference INFO column explicitly.
        vep=[x for x in vep if x not in info]
        writer=csv.writer(f,delimiter="\t")
        writer.writerow(["CHROM","POS","ID","REF","ALT"]+info+vep)
        for record in v:
            for index,alt in enumerate(record.alts or [],1):
                write_transcripts(writer,record,index,annotations(record,keys,index),info,vep)

if __name__=="__main__":
    main()
