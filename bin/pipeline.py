#!/usr/bin/env python3
"""Variant preprocessing, population counts, export and enrichment."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import platform
import re
import sqlite3
import subprocess
from collections import Counter
from pathlib import Path

import pysam
from vcf_to_tsv import (CLINVAR_FIELDS, CLINVAR_EXPORT_FIELDS, VEP_FIELDS,
                        annotations, clinvar_stars, format_info, write_transcripts)

REFERENCE_FIELDS = [
    "gnomad_exomes_AC_nfe", "gnomad_exomes_AN_nfe",
    "gnomad_exomes_non_cancer_AC_nfe", "gnomad_exomes_non_cancer_AN_nfe"
]
COMPARISONS = {
    "NFE": REFERENCE_FIELDS[:2],
    "NFE_non_cancer": REFERENCE_FIELDS[2:]
}
FIXED = ["CHROM", "POS", "ID", "REF", "ALT", "SYMBOL", "Consequence"]
COUNT_COLUMNS = FIXED + ["population_id", "population", "sample_count", "AC", "AN", "AF", "NS"] + REFERENCE_FIELDS + CLINVAR_EXPORT_FIELDS

def run(command):
    subprocess.run([str(x) for x in command], check=True)

def read_json(path):
    return json.loads(Path(path).read_text())

def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + "\n")

def read_list(path):
    values = [s.strip() for s in Path(path).read_text().splitlines()
              if s.strip() and not s.lstrip().startswith("#")]
    if not values or len(values) != len(set(values)):
        raise ValueError(f"{path}: require nonempty, unique entries")
    if any(any(c.isspace() for c in s) for s in values):
        raise ValueError(f"{path}: require one identifier per line")
    return values

def validate(a, p):
    if p["alternative"] not in ("greater", "two-sided"):
        raise ValueError("alternative must be greater or two-sided")
    if p["cluster_fdr"] not in ("global", "within_population"):
        raise ValueError("cluster_fdr must be global or within_population")
    if not (0 < p["alpha"] < 1 and 0 < p["confidence"] < 1):
        raise ValueError("alpha and confidence must lie in (0,1)")
    if p["min_reference_an"] < 1:
        raise ValueError("min_reference_an must be >=1")
    with pysam.FastaFile(a.fasta) as f:
        lengths = dict(zip(f.references, f.lengths))
    baseline = None
    header_contigs_not_in_fasta = set()
    for name in a.vcfs:
        with pysam.VariantFile(name) as v:
            ids = set(v.header.samples)
            if not ids or "GT" not in v.header.formats:
                raise ValueError(f"{name}: requires hard-called FORMAT/GT and samples")
            if baseline is None:
                baseline = ids
            elif ids != baseline:
                raise ValueError("Input VCF shards must contain the same sample IDs")
            # Chromosome shards often retain a genome-wide contig dictionary.
            # Unused header entries need not occur in the normalization FASTA.
            # Actual records are checked by bcftools norm -f ... -c e below.
            if not set(v.header.contigs).intersection(lengths):
                raise ValueError(f"{name}: VCF header and FASTA share no contig names; check chr prefixes/reference")
            header_contigs_not_in_fasta.update(set(v.header.contigs) - set(lengths))
    selected = read_list(a.samples) if a.samples else sorted(baseline)
    missing = set(selected) - baseline
    if missing:
        raise ValueError(f"Requested samples absent from VCF: {sorted(missing)[:10]}")
    mapping = {}
    if a.populations:
        with open(a.populations) as f:
            reader = csv.DictReader(f, delimiter="\t")
            if reader.fieldnames != ["sample_id", "population"]:
                raise ValueError("Population file header must be sample_id<TAB>population")
            for row in reader:
                if None in row or any(row.get(k) is None for k in reader.fieldnames):
                    raise ValueError("Malformed population row")
                sid, label = row["sample_id"].strip(), row["population"].strip()
                if not sid or not label or label == "ALL":
                    raise ValueError("Population rows require sample_id and nonempty label; ALL is reserved")
                if sid in mapping:
                    raise ValueError(f"Duplicate population assignment for {sid}")
                mapping[sid] = label
        missing_mapping = set(selected) - mapping.keys()
        if missing_mapping:
            raise ValueError(f"Selected samples without population: {sorted(missing_mapping)[:10]}")
    groups = [{"id":"ALL", "label":"ALL", "suffix":"", "sample_count":len(selected)}]
    group_lines = []
    if mapping:
        labels = sorted({mapping[s] for s in selected})
        codes = {label:f"POP{i:04d}" for i,label in enumerate(labels, 1)}
        for label in labels:
            groups.append({"id":codes[label], "label":label, "suffix":"_"+codes[label],
                           "sample_count":sum(mapping[s] == label for s in selected)})
        group_lines = [s + "\t" + codes[mapping[s]] + "\n" for s in selected]
    Path("selected.ids").write_text("\n".join(selected) + "\n")
    Path("filltags.groups.tsv").write_text("".join(group_lines))
    genes = read_list(a.genes) if a.genes else []
    Path("genes.txt").write_text("\n".join(genes) + ("\n" if genes else ""))
    intervals = []
    if a.bed:
        for line in Path(a.bed).read_text().splitlines():
            if not line.strip() or line.lstrip().startswith(("#","track","browser")):
                continue
            x = line.split()
            if len(x) < 3:
                raise ValueError("BED needs chromosome, start, end")
            chrom, start, end = x[0], int(x[1]), int(x[2])
            if chrom not in lengths or not 0 <= start < end <= lengths[chrom]:
                raise ValueError(f"Invalid BED interval: {line}")
            intervals.append(f"{chrom}\t{start}\t{end}\n")
        if not intervals:
            raise ValueError("Supplied BED contains no intervals")
    Path("regions.bed").write_text("".join(intervals))
    metadata = {
        "groups":groups, "selected_sample_count":len(selected),
        "sample_ids_sha256":hashlib.sha256(("\n".join(sorted(selected))+"\n").encode()).hexdigest(),
        "ignored_population_rows":len(set(mapping)-set(selected)),
        "bed_intervals":len(intervals), "genes":genes,
        "header_contigs_not_in_fasta":sorted(header_contigs_not_in_fasta),
        "bcftools":subprocess.check_output(["bcftools","--version"], text=True).splitlines()[0],
        "python":platform.python_version(), "pysam":pysam.__version__
    }
    write_json("groups.json", metadata)
    write_json("validation.json", metadata)

def prepare(a, p):
    command = ["bcftools","view",a.vcf,"-S",a.samples,"-Ob","-o","subset.bcf"]
    if Path(a.bed).stat().st_size:
        command += ["-T",a.bed,"--targets-overlap","1"]
    run(command)
    source = "subset.bcf"
    before = hashlib.sha256()
    if p["skip_vep"]:
        # Preannotated reuse is safe only for already biallelic, normalized alleles.
        with pysam.VariantFile(source) as v:
            if "CSQ" not in v.header.info:
                raise ValueError("skip_vep requires VEP CSQ in each input")
            for rec in v:
                if len(rec.alts or []) != 1:
                    raise ValueError("skip_vep does not accept multiallelic input")
                before.update(f"{rec.contig}:{rec.pos}:{rec.ref}:{rec.alts}\n".encode())
    if p["genotype_filter"]:
        run(["bcftools","+setGT",source,"-Ob","-o","masked.bcf","--","-t","q",
             "-n",".","-i",p["genotype_filter"]])
        source = "masked.bcf"
    run(["bcftools","+setGT",source,"-Ob","-o","complete.bcf","--","-t","./x","-n","."])
    run(["bcftools","norm","complete.bcf","-f",a.fasta,"-c","e","-m","-any",
         "--multi-overlaps","0","-Ob","-o","normalized.bcf"])
    if p["skip_vep"]:
        after = hashlib.sha256()
        with pysam.VariantFile("normalized.bcf") as v:
            for rec in v:
                after.update(f"{rec.contig}:{rec.pos}:{rec.ref}:{rec.alts}\n".encode())
        if before.digest() != after.digest():
            raise ValueError("Normalization changed preannotated alleles; run with skip_vep=false")
    run(["bcftools","view","normalized.bcf","-m2","-M2","-v","snps,indels",
         "-Ob","-o","small.bcf"])
    out = a.prefix + ".prepared.vcf.gz"
    run(["bcftools","sort","small.bcf","-Oz","-o",out])
    run(["bcftools","index","-f",out])
    for name in ["subset.bcf","masked.bcf","complete.bcf","normalized.bcf","small.bcf"]:
        Path(name).unlink(missing_ok=True)

def filltags(a, p):
    # Recreate recalculated INFO tags, including their header definitions.
    # Otherwise a source Number/Type mismatch (e.g. F_MISSING Number=A)
    # prevents fill-tags from running even though it will replace the values.
    recalculate = ["AC", "AN", "AF", "MAF", "NS", "AC_Het", "AC_Hom",
                   "AC_Hemi", "HWE", "F_MISSING"]
    with pysam.VariantFile(a.vcf) as v:
        old = [f"INFO/{tag}" for tag in v.header.info
               if tag in recalculate or
               re.fullmatch(r"(AC|AN|AF|MAF|NS|AC_Het|AC_Hom|AC_Hemi|HWE|F_MISSING)_POP[0-9]+", tag)]
    source = a.vcf
    if old:
        run(["bcftools","annotate",source,"-x",",".join(old),"-Ob","-o","clean.bcf"])
        source = "clean.bcf"
    run(["bcftools","+fill-tags",source,"-Ob","-o","overall.bcf","--",
         "-t",",".join(recalculate)])
    metadata = read_json(a.manifest)
    source = "overall.bcf"
    if len(metadata["groups"]) > 1:
        run(["bcftools","+fill-tags",source,"-Ob","-o","populations.bcf","--",
             "-S",a.groups,"-t","AC,AN,AF,NS"])
        source = "populations.bcf"
    include = []
    if p["remove_zero_ac"]:
        include.append("INFO/AC>0")
    if p["site_filter"]:
        include.append("(" + p["site_filter"] + ")")
    out = a.prefix + ".counts.vcf.gz"
    command = ["bcftools","view",source,"-Oz","-o",out]
    if include:
        command += ["-i"," && ".join(include)]
    run(command)
    run(["bcftools","index","-f",out])
    with pysam.VariantFile(out) as v:
        for group in metadata["groups"]:
            for tag in ("AC","AN"):
                if tag + group["suffix"] not in v.header.info:
                    raise ValueError(f"fill-tags did not create {tag + group['suffix']}")
    for name in ["clean.bcf","overall.bcf","populations.bcf"]:
        Path(name).unlink(missing_ok=True)

def windows(a, p):
    size = int(p["window_size"])
    occupied = set()
    with pysam.VariantFile(a.vcf) as v:
        for rec in v:
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", rec.contig):
                raise ValueError(
                    f"Unsupported contig name in retained variant records: {rec.contig}. "
                    "This contig contains actual records, not just a header declaration; "
                    "use a BED file to restrict the analysis to supported contigs if appropriate."
                )
            start = ((rec.pos - 1) // size) * size + 1
            occupied.add((rec.contig, start, start + size - 1))
    Path("windows.tsv").write_text("".join(f"{c}\t{s}\t{e}\n" for c,s,e in sorted(occupied)))

def concat(a, p):
    # Every input is a single-chromosome VCF; sort by first position before concat.
    paths = []
    for name in a.vcfs:
        with pysam.VariantFile(name) as v:
            rec = next(v, None)
            if rec is not None:
                paths.append((rec.contig, rec.pos, str(name)))
    if not paths:
        raise ValueError("No nonempty VCFs to concatenate")
    Path("files.txt").write_text("".join(x[2]+"\n" for x in sorted(paths)))
    run(["bcftools","concat","-a","-f","files.txt","-Ob","-o","combined.bcf"])
    run(["bcftools","sort","combined.bcf","-Oz","-o",a.output])
    run(["bcftools","index","-f",a.output])
    Path("combined.bcf").unlink()

def scalar_info(rec, key):
    if key not in rec.info:
        return None
    x = rec.info[key]
    if isinstance(x, (tuple,list)):
        if len(x) != 1:
            raise ValueError(f"Expected biallelic scalar INFO/{key}, got {x}")
        x = x[0]
    return x

def display(x):
    return "NA" if x is None else str(x)

def reference_counts_from_csq(annotations, mapping):
    """Deduplicate transcripts, retaining ambiguous counts as raw &-joined text.

    Only the mapped reference count fields are numeric. An ampersand in these
    fields denotes multiple source values, even when those values are equal.
    Conflicting scalar values across transcripts are ambiguous too.
    """
    result = {}
    for dest, source in mapping.items():
        values = set()
        for ann in annotations:
            raw = ann.get(source, "")
            if raw in (None, "", ".", "NA", "-"):
                continue
            raw = str(raw)
            if "&" not in raw:
                count(raw)  # Still reject malformed scalar counts.
            values.add(raw)
        if len(values) > 1 or any("&" in raw for raw in values):
            result[dest] = "&".join(sorted(values))
        else:
            result[dest] = count(next(iter(values), None))
    return result

def ambiguous_reference_fields(refs):
    return [key for key in REFERENCE_FIELDS
            if isinstance(refs.get(key), str) and "&" in refs[key]]

def export(a, p):
    metadata = read_json(a.manifest)
    wanted = set(Path(a.genes).read_text().splitlines())
    v = pysam.VariantFile(a.vcf)
    if "CSQ" not in v.header.info:
        raise ValueError("No VEP CSQ header")
    description = v.header.info["CSQ"].description
    if "Format:" not in description:
        raise ValueError("Cannot parse CSQ format")
    keys = description.split("Format:",1)[1].strip().strip('"').split("|")
    if "SYMBOL" not in keys:
        raise ValueError("VEP SYMBOL is required")
    mapping = p["reference_csq_fields"]
    if set(mapping) != set(REFERENCE_FIELDS):
        raise ValueError("reference_csq_fields must map the four gnomAD AC/AN fields")
    missing_fields = set(mapping.values()) - set(keys)
    if missing_fields:
        raise ValueError("VEP CSQ is missing reference count fields: " + ", ".join(sorted(missing_fields)) +
                         ". Configure VEP to emit both NFE AC/AN sets; AF-only annotations are insufficient.")
    if p.get("clinvar_vcf"):
        missing_clinvar = set(CLINVAR_FIELDS) - set(keys)
        if missing_clinvar:
            raise ValueError("VEP CSQ is missing requested custom ClinVar fields: " +
                             ", ".join(sorted(missing_clinvar)) +
                             ". Run VEP with skip_vep=false and the configured local ClinVar VCF.")
    flag = "GNOMAD_AMBIGUOUS_COUNTS"
    if flag not in v.header.info:
        v.header.info.add(flag, ".", "String",
                          "Custom gnomAD count fields with multiple or conflicting values; "
                          "affected reference tests are skipped; original CSQ is retained")
    selected = pysam.VariantFile(a.prefix+".selected.vcf.gz","wz",header=v.header)
    info = list(dict.fromkeys(p["info_cols"]))
    transcript_fields = [x for x in VEP_FIELDS
                         if (x in keys or x in REFERENCE_FIELDS or x in CLINVAR_EXPORT_FIELDS) and x not in info]
    transcript_header = ["CHROM","POS","ID","REF","ALT"] + info + transcript_fields
    variant_header = list(dict.fromkeys(FIXED + info + REFERENCE_FIELDS + CLINVAR_EXPORT_FIELDS +
                                      ["gnomad_ambiguous_count_fields"]))
    with gzip.open(a.prefix+".all_transcripts.tsv.gz","wt") as all_t, \
         gzip.open(a.prefix+".selected_transcripts.tsv.gz","wt") as selected_t, \
         gzip.open(a.prefix+".selected_variants.tsv.gz","wt") as var_f, \
         gzip.open(a.prefix+".counts_for_tests.tsv.gz","wt") as counts_f:
        all_writer = csv.writer(all_t,delimiter="\t"); all_writer.writerow(transcript_header)
        selected_writer = csv.writer(selected_t,delimiter="\t"); selected_writer.writerow(transcript_header)
        variants_writer = csv.DictWriter(var_f,fieldnames=variant_header,delimiter="\t")
        variants_writer.writeheader()
        counts_writer = csv.DictWriter(counts_f,fieldnames=COUNT_COLUMNS,delimiter="\t")
        counts_writer.writeheader()
        for rec in v:
            if len(rec.alts or []) != 1:
                raise ValueError("Pipeline export requires biallelic input")
            anns = annotations(rec,keys,1)
            refs = reference_counts_from_csq(anns, mapping)
            ambiguous = ambiguous_reference_fields(refs)
            if flag in rec.info:
                del rec.info[flag]
            if ambiguous:
                rec.info[flag] = tuple(ambiguous)
            for ann in anns:
                # Preserve each transcript's raw annotation, including text &.
                mapped = {dest: ann.get(source, "") for dest, source in mapping.items()}
                ann.update(mapped)
            symbols = {s for ann in anns for s in ann.get("SYMBOL","").split("&") if s}
            consequences = {s for ann in anns for s in ann.get("Consequence","").split("&") if s}
            keep = not wanted or bool(wanted & symbols)
            write_transcripts(all_writer,rec,1,anns,info,transcript_fields)
            if not keep:
                continue
            selected.write(rec)
            write_transcripts(selected_writer,rec,1,anns,info,transcript_fields)
            row = {"CHROM":rec.contig,"POS":rec.pos,"ID":rec.id or ".","REF":rec.ref,
                   "ALT":rec.alts[0],"SYMBOL":";".join(sorted(symbols)) or "NA",
                   "Consequence":";".join(sorted(consequences)) or "NA"}
            # ClinVar annotations describe the allele, not transcript counts.
            # Deduplicate repeated transcript values without splitting raw & text
            # or choosing one clinical classification over another.
            clinvar_values = {}
            for field in CLINVAR_FIELDS:
                observed = dict.fromkeys(str(ann[field]) for ann in anns
                                         if ann.get(field) not in (None, "", ".", "NA", "-"))
                clinvar_values[field] = ";".join(observed) or "NA"
            clinvar_values["ClinVar_stars"] = clinvar_stars(clinvar_values["ClinVar_CLNREVSTAT"])
            row.update(clinvar_values)
            values = {key:format_info(rec,key,0) for key in info}
            values.update({key:display(value) for key,value in refs.items()})
            values.update(clinvar_values)
            values["gnomad_ambiguous_count_fields"] = ";".join(ambiguous) or "NA"
            variants_writer.writerow({**row,**values})
            refs = {key:display(value) for key,value in refs.items()}
            for group in metadata["groups"]:
                counts = {key:display(scalar_info(rec,key+group["suffix"])) for key in ["AC","AN","AF","NS"]}
                counts_writer.writerow({**row,**refs,**counts,"population_id":group["id"],
                                        "population":group["label"],"sample_count":group["sample_count"]})
    selected.close(); v.close()
    pysam.tabix_index(a.prefix+".selected.vcf.gz",preset="vcf",csi=True,force=True)

def count(x):
    if x in (None,"","NA","."):
        return None
    value = int(x)
    if str(value) != str(x) or value < 0:
        raise ValueError(f"Invalid integer count: {x}")
    return value

def compute_test(ac, an, rac, ran, alternative, confidence, minimum):
    from scipy.stats import fisher_exact
    from scipy.stats.contingency import odds_ratio
    for c,n in [(ac,an),(rac,ran)]:
        if c is not None and n is not None and c > n:
            raise ValueError(f"AC {c} exceeds AN {n}")
    if ac is None or an is None or an == 0:
        return {"test_status":"no_cohort_alleles"}
    if rac is None or ran is None:
        return {"test_status":"missing_reference_counts"}
    if ran < minimum:
        return {"test_status":"insufficient_reference_AN"}
    if ac+rac == 0 or an-ac+ran-rac == 0:
        return {"test_status":"uninformative_table"}
    table = [[ac,an-ac],[rac,ran-rac]]
    estimate = odds_ratio(table,kind="conditional")
    ci = estimate.confidence_interval(confidence_level=confidence,alternative="two-sided")
    return {"test_status":"tested", "OR":float(estimate.statistic),
            "CI_low":float(ci.low),"CI_high":float(ci.high),
            "p_value":float(fisher_exact(table,alternative=alternative).pvalue)}

def bh_update(db, where, values, column):
    if column not in ("q_within_population","q_across_populations"):
        raise ValueError("Invalid q-value column")
    m = db.execute("SELECT count(*) FROM results WHERE "+where+" AND p IS NOT NULL",values).fetchone()[0]
    rank, current = m, 1.0
    cursor = db.execute("SELECT id,p FROM results WHERE "+where+" AND p IS NOT NULL ORDER BY p DESC,id DESC",values)
    for rid,pvalue in cursor:
        current = min(current,pvalue*m/rank,1.0)
        rank -= 1
        db.execute(f"UPDATE results SET {column}=? WHERE id=?",(current,rid))
    return m

RAW_STATISTICS = ["reference","reference_AC","reference_AN","reference_AF","cohort_non_alt","reference_non_alt",
                  "test_status","OR","CI_low","CI_high","p_value"]

def test_rows(a, p):
    with gzip.open(a.prefix+".raw_tests.tsv.gz","wt") as out:
        writer=csv.DictWriter(out,fieldnames=COUNT_COLUMNS+RAW_STATISTICS,delimiter="\t")
        writer.writeheader()
        for filename in a.tables:
            with gzip.open(filename,"rt") as f:
                reader=csv.DictReader(f,delimiter="\t")
                if reader.fieldnames != COUNT_COLUMNS:
                    raise ValueError("Unexpected count table schema")
                for row in reader:
                    ac,an=count(row["AC"]),count(row["AN"])
                    for ref,(acf,anf) in COMPARISONS.items():
                        if ambiguous_reference_fields({acf:row[acf], anf:row[anf]}):
                            # Never combine source counts or choose one source arbitrarily.
                            # Invalidate the pair together; raw fields remain in the row.
                            rac = ran = None
                            stats = {"test_status":"ambiguous_reference_counts"}
                        else:
                            rac,ran=count(row[acf]),count(row[anf])
                            stats=compute_test(ac,an,rac,ran,p["alternative"],p["confidence"],p["min_reference_an"])
                        stats.update(reference=ref,reference_AC=rac,reference_AN=ran,
                            reference_AF=rac/ran if rac is not None and ran else None,
                            cohort_non_alt=an-ac if ac is not None and an is not None else None,
                            reference_non_alt=ran-rac if rac is not None and ran is not None else None)
                        writer.writerow({**row,**{key:display(stats.get(key)) for key in RAW_STATISTICS}})

def enrich(a, p):
    import scipy
    metadata = read_json(a.manifest)
    dbfile = Path("enrichment.work.sqlite")
    dbfile.unlink(missing_ok=True)
    db = sqlite3.connect(dbfile)
    db.execute("CREATE TABLE counts (id INTEGER PRIMARY KEY, key TEXT, population_id TEXT, payload TEXT, UNIQUE(key,population_id))")
    db.execute("""CREATE TABLE results (id INTEGER PRIMARY KEY, count_id INTEGER, population_id TEXT,
        reference TEXT, family TEXT, payload TEXT, p REAL, q_within_population REAL, q_across_populations REAL)""")
    statuses = Counter()
    for filename in sorted(a.tables):
        with gzip.open(filename,"rt") as f:
            reader=csv.DictReader(f,delimiter="\t")
            if reader.fieldnames != COUNT_COLUMNS+RAW_STATISTICS:
                raise ValueError("Unexpected raw test table schema")
            for raw in reader:
                row={key:raw[key] for key in COUNT_COLUMNS}
                key=":".join(row[x] for x in ["CHROM","POS","REF","ALT"])
                # References are separate hypotheses; duplicate key/population/reference is an input error.
                unique_key=key+":"+raw["reference"]
                try:
                    cid=db.execute("INSERT INTO counts(key,population_id,payload) VALUES (?,?,?)",
                        (unique_key,row["population_id"],json.dumps(row))).lastrowid
                except sqlite3.IntegrityError as e:
                    raise ValueError(f"Duplicate variant inputs: {key}, {row['population']}") from e
                family="overall" if row["population_id"]=="ALL" else "clusters"
                stats={"test_status":raw["test_status"]}
                for field in RAW_STATISTICS:
                    if field in ("reference","test_status"):
                        continue
                    value=raw[field]
                    stats[field]=None if value in ("NA",".","") else (count(value) if field in ("reference_AC","reference_AN","cohort_non_alt","reference_non_alt") else float(value))
                if raw["reference"] not in COMPARISONS:
                    raise ValueError("Unknown reference in raw test table")
                statuses[(family,raw["reference"],raw["test_status"])]+=1
                db.execute("INSERT INTO results(count_id,population_id,reference,family,payload,p) VALUES (?,?,?,?,?,?)",
                    (cid,row["population_id"],raw["reference"],family,json.dumps(stats),stats.get("p_value")))
    db.commit()
    db.execute("CREATE INDEX result_p ON results(reference,family,p DESC)")
    families = {}
    for ref in COMPARISONS:
        for group in metadata["groups"]:
            m = bh_update(db,"reference=? AND population_id=?",(ref,group["id"]),"q_within_population")
            families[ref+":"+group["id"]] = m
        for family in ("overall","clusters"):
            m = bh_update(db,"reference=? AND family=?",(ref,family),"q_across_populations")
            families[ref+":"+family+"_combined"] = m
    db.commit()
    statistics = ["reference","reference_AC","reference_AN","reference_AF","cohort_non_alt","reference_non_alt",
                  "test_status","OR","CI_low","CI_high","p_value","q_within_population","q_across_populations","q_value","enriched"]
    two_sided = p["alternative"] == "two-sided"
    if two_sided:
        statistics.append("depleted")
    enriched_n = Counter()
    depleted_n = Counter()
    for family in ("overall","clusters"):
        for ref in COMPARISONS:
            with gzip.open(f"{family}.{ref}.tsv.gz","wt") as f:
                writer = csv.DictWriter(f,fieldnames=COUNT_COLUMNS+statistics,delimiter="\t")
                writer.writeheader()
                query = """SELECT c.payload,r.payload,r.q_within_population,r.q_across_populations
                    FROM results r JOIN counts c ON c.id=r.count_id
                    WHERE r.family=? AND r.reference=? ORDER BY c.id"""
                for payload,stats,qwithin,qglobal in db.execute(query,(family,ref)):
                    row, stats = json.loads(payload),json.loads(stats)
                    qvalue = qglobal if p["cluster_fdr"] == "global" or family == "overall" else qwithin
                    significant = (stats["test_status"] == "tested" and
                                   qvalue is not None and qvalue <= p["alpha"] and
                                   stats.get("OR") is not None)
                    enriched = bool(significant and stats["OR"] > 1)
                    enriched_n[family+":"+ref] += enriched
                    stats.update(reference=ref,q_within_population=qwithin,q_across_populations=qglobal,
                                 q_value=qvalue,enriched=enriched)
                    if two_sided:
                        depleted = bool(significant and stats["OR"] < 1)
                        stats["depleted"] = depleted
                        depleted_n[family+":"+ref] += depleted
                    row.update({k:display(stats.get(k)) for k in statistics})
                    writer.writerow(row)
    summary = {"selected_variants":db.execute("SELECT count(*) FROM results WHERE family=? AND reference=?",("overall","NFE")).fetchone()[0],
               "groups":metadata,"test_families":families,
               "status_counts":{":".join(k):v for k,v in statuses.items()},
               "enriched_counts":dict(enriched_n),
               "alternative":p["alternative"],"alpha":p["alpha"],"confidence":p["confidence"],
               "cluster_fdr":p["cluster_fdr"],"scipy":scipy.__version__,"python":platform.python_version(),
               "OR":"conditional MLE; exact two-sided marginal confidence interval; no pseudocount",
               "enriched":"testable AND q_value<=alpha AND OR>1; inspect test_status when False",
               "BH":"all chromosomes pooled; overall separate from cluster family; each reference separate"}
    if two_sided:
        summary["depleted_counts"] = dict(depleted_n)
        summary["depleted"] = "testable AND q_value<=alpha AND OR<1; reported only for two-sided tests"
    write_json("enrichment.summary.json",summary)
    db.close()
    dbfile.unlink()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",choices=["validate","prepare","filltags","windows","concat","export","tests","enrich"])
    parser.add_argument("--settings",required=True)
    for field in ["vcf","fasta","samples","populations","bed","genes","manifest","groups","prefix","output"]:
        parser.add_argument("--"+field)
    parser.add_argument("--vcfs",nargs="+")
    parser.add_argument("--tables",nargs="+")
    a = parser.parse_args()
    function = test_rows if a.step == "tests" else globals()[a.step]
    function(a,read_json(a.settings))

if __name__ == "__main__":
    main()
