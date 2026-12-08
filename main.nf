nextflow.enable.dsl=2
def sh(x) { "'" + x.toString().replace("'", "'\"'\"'") + "'" }

process VALIDATE_INPUTS {
    label 'analysis'
    publishDir "${params.outdir}/qc", mode:'copy'
    input:
    path vcfs, stageAs:'inputs??/*'
    path fasta, stageAs:'fasta/*'
    path fai, stageAs:'fasta/*'
    path samples, stageAs:'optional/samples.ids'
    path populations, stageAs:'optional/populations.tsv'
    path bed, stageAs:'optional/regions.bed'
    path genes, stageAs:'optional/genes.txt'
    path settings
    output:
    tuple path('selected.ids'), path('filltags.groups.tsv'), path('groups.json'), path('regions.bed'), path('genes.txt'), emit: meta
    path 'validation.json'
    script:
    def optional = [samples:samples, populations:populations, bed:bed, genes:genes]
        .findAll { _key, value -> value }.collect { k,v -> "--${k} ${sh(v)}" }.join(' ')
    """
    pipeline.py validate --settings ${sh(settings)} --fasta ${sh(fasta)} \
      --vcfs ${vcfs.collect { vcfPath -> sh(vcfPath) }.join(' ')} ${optional}
    """
}
process PREPARE_VCFS {
    label 'analysis'
    tag "${shard}"
    input:
    tuple val(shard), path(vcf, stageAs:'input/*'), path(samples), path(groups), path(manifest), path(bed), path(genes)
    path fasta, stageAs:'fasta/*'
    path fai, stageAs:'fasta/*'
    path settings
    output:
    tuple val(shard), path("${shard}.prepared.vcf.gz"), path("${shard}.prepared.vcf.gz.csi")
    script:
    """
    pipeline.py prepare --settings ${sh(settings)} --vcf ${sh(vcf)} --fasta ${sh(fasta)} \
      --samples ${sh(samples)} --bed ${sh(bed)} --prefix ${sh(shard)}
    """
}
process FILL_TAGS {
    label 'analysis'
    tag "${shard}"
    publishDir "${params.outdir}/counts", mode:'copy', pattern:'*.vcf.gz*'
    input:
    tuple val(shard), path(vcf, stageAs:'input/*'), path(index, stageAs:'input/*'), path(samples), path(groups), path(manifest), path(bed), path(genes)
    path settings
    output:
    tuple val(shard), path("${shard}.counts.vcf.gz"), path("${shard}.counts.vcf.gz.csi")
    script:
    """
    pipeline.py filltags --settings ${sh(settings)} --vcf ${sh(vcf)} \
      --groups ${sh(groups)} --manifest ${sh(manifest)} --prefix ${sh(shard)}
    """
}
process PLAN_WINDOWS {
    label 'analysis'
    tag "${shard}"
    input:
    tuple val(shard), path(vcf, stageAs:'input/*'), path(index, stageAs:'input/*')
    path settings
    output:
    tuple val(shard), path(vcf), path(index), path('windows.tsv')
    script:
    """
    pipeline.py windows --settings ${sh(settings)} --vcf ${sh(vcf)}
    """
}
process ANNOTATE_CHUNKS {
    label 'vep'
    tag "${chrom}:${start}-${stop}"
    publishDir "${params.outdir}/logs", mode:'copy', pattern:'*.vep.log'
    input:
    tuple val(chunk), val(chrom), val(start), val(stop), path(vcf, stageAs:'input/*'), path(index, stageAs:'input/*')
    path fasta, stageAs:'fasta/*'
    path fai, stageAs:'fasta/*'
    path cache
    path clinvar_vcf, stageAs:'clinvar/clinvar.vcf.gz'
    path clinvar_index, stageAs:'clinvar/clinvar.vcf.gz.tbi'
    output:
    tuple val(chrom), path("${chunk}.vep.vcf.gz"), path("${chunk}.vep.vcf.gz.csi"), emit: data
    path '*.vep.log', emit: logs
    script:
    def out = "${chunk}.vep.vcf.gz"
    def region = "${chrom}:${start}-${stop}"
    def positionFilter = "POS>=${start} && POS<=${stop}"
    if (params.skip_vep) {
        """
        bcftools view -G -r ${sh(region)} -i ${sh(positionFilter)} -Oz -o ${sh(out)} ${sh(vcf)}
        bcftools index -f ${sh(out)}
        echo 'Preannotated test/reuse mode: VEP skipped' > ${sh(chunk + '.vep.log')}
        """
    } else {
        def opts = [
          '--cache','--offline','--assembly', sh(params.assembly),
          '--cache_version', sh(params.vep_version),
          '--dir_cache', sh(cache), '--fasta', sh(fasta),
          '--format','vcf','--vcf','--compress_output','bgzip',
          '--symbol','--allele_number','--force_overwrite',
          '--no_stats','--warning_file','STDERR',
          '--output_file', sh(out)
        ].join(' ')
        if (clinvar_vcf) {
            def clinvarCustom = "file=${clinvar_vcf},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN"
            opts += " --custom ${sh(clinvarCustom)}"
        }
        if (params.enable_loftee) {
            def db = "${cache}/loftee_db_${params.assembly}"
            def lof = "LoF,loftee_path:${cache}/loftee_${params.assembly},human_ancestor_fa:${db}/human_ancestor.fa.gz"
            lof += params.assembly == 'GRCh38' ?
              ",gerp_bigwig:${db}/gerp_conservation_scores.homo_sapiens.GRCh38.bw,conservation_file:${db}/loftee.sql" :
              ",conservation_file:${db}/phylocsf_gerp.sql"
            opts += " --dir_plugins ${sh(cache.toString() + '/loftee_' + params.assembly)} --plugin ${sh(lof + params.loftee_flags)}"
        } else {
            opts += " --dir_plugins ${sh(cache.toString() + '/Plugins')}"
        }
        if (params.enable_cadd) {
            def indels = params.cadd_indels ?: (params.assembly == 'GRCh38' ?
                'gnomad.genomes.r4.0.indel.tsv.gz' : 'gnomad.genomes-exomes.r4.0.indel.tsv.gz')
            opts += " --plugin ${sh('CADD,' + cache + '/CADD_' + params.assembly + '/whole_genome_SNVs.tsv.gz,' + cache + '/CADD_' + params.assembly + '/' + indels)}"
        }
        if (params.enable_context) opts += ' --plugin CONTEXT'
        """
        export PERL5LIB=${sh(cache.toString() + '/Plugins')}:\${PERL5LIB:-}
        bcftools view -G -r ${sh(region)} -i ${sh(positionFilter)} -Ov -o chunk.vcf ${sh(vcf)}
        vep --input_file chunk.vcf ${opts} ${params.vep_flags} 2> ${sh(chunk + '.vep.log')}
        bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' chunk.vcf > before.keys
        bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' ${sh(out)} > after.keys
        diff before.keys after.keys
        bcftools index -f ${sh(out)}
        """
    }
}
process CONCATENATE_CHUNKS {
    label 'analysis'
    tag "${chrom}"
    publishDir "${params.outdir}/vcf/chromosomes", mode:'copy'
    input:
    tuple val(chrom), path(vcfs, stageAs:'parts??/*'), path(indices, stageAs:'parts??/*')
    path settings
    output:
    tuple val(chrom), path("${chrom}.vep.vcf.gz"), path("${chrom}.vep.vcf.gz.csi")
    script:
    """
    pipeline.py concat --settings ${sh(settings)} --vcfs ${vcfs.collect { vcfPath -> sh(vcfPath) }.join(' ')} \
      --output ${sh(chrom + '.vep.vcf.gz')}
    """
}
process CONCATENATE_CHROMOSOMES {
    label 'analysis'
    cpus 2
    memory '64 GB'
    time '24h'
    publishDir "${params.outdir}/vcf", mode:'copy'
    input:
    tuple path(vcfs, stageAs:'parts??/*'), path(indices, stageAs:'parts??/*')
    path settings
    output:
    path 'all.vep.vcf.gz*'
    script:
    """
    python - ${vcfs.collect { vcfPath -> sh(vcfPath) }.join(' ')} <<'PY_ORDER'
import subprocess
import sys
from pathlib import Path
import pysam

paths = sys.argv[1:]
if not paths:
    raise SystemExit('No chromosome VCFs supplied')
with pysam.VariantFile(paths[0]) as first:
    contig_order = {chrom: i for i, chrom in enumerate(first.header.contigs)}
ordered = []
seen = set()
expected = 0
for path in paths:
    indexed = subprocess.check_output(['bcftools', 'index', '-s', path], text=True)
    populated = []
    for line in indexed.splitlines():
        fields = line.split('\\t')
        if len(fields) != 3 or fields[2] == '.':
            raise SystemExit('Missing record-count index metadata: ' + path)
        records = int(fields[2])
        if records:
            populated.append((fields[0], records))
    if not populated:
        continue
    if len(populated) != 1:
        raise SystemExit('Expected one chromosome per input VCF: ' + path)
    chrom, records = populated[0]
    if chrom not in contig_order:
        raise SystemExit('Chromosome absent from first VCF header: ' + chrom)
    if chrom in seen:
        raise SystemExit('More than one input VCF for chromosome: ' + chrom)
    seen.add(chrom)
    expected += records
    ordered.append((contig_order[chrom], path))
if not ordered:
    raise SystemExit('No nonempty chromosome VCFs supplied')
Path('genome_files.txt').write_text(''.join(path + '\\n' for _, path in sorted(ordered)))
Path('expected_records.txt').write_text(str(expected) + '\\n')
print('Concatenating', len(ordered), 'chromosomes;', expected, 'records expected')
PY_ORDER
    bcftools concat --threads ${task.cpus} -f genome_files.txt -Oz -o all.vep.vcf.gz
    bcftools index -f all.vep.vcf.gz
    python - <<'PY_CHECK'
import subprocess
from pathlib import Path
expected = int(Path('expected_records.txt').read_text())
observed = int(subprocess.check_output(['bcftools', 'index', '-n', 'all.vep.vcf.gz'], text=True))
if observed != expected:
    raise SystemExit('Record-count mismatch: expected ' + str(expected) + ', observed ' + str(observed))
print('Verified genome VCF:', observed, 'records')
PY_CHECK
    """
}

process SELECT_GENES_AND_EXPORT {
    label 'analysis'
    tag "${chrom}"
    publishDir "${params.outdir}/tables", mode:'copy', pattern:'*.tsv.gz'
    publishDir "${params.outdir}/selected", mode:'copy', pattern:'*.selected.vcf.gz*'
    input:
    tuple val(chrom), path(vcf, stageAs:'input/*'), path(index, stageAs:'input/*')
    path manifest
    path genes
    path settings
    output:
    path '*.counts_for_tests.tsv.gz', emit: counts
    path '*.all_transcripts.tsv.gz', emit: all_transcripts
    path '*.selected_transcripts.tsv.gz', emit: selected_transcripts
    path '*.selected_variants.tsv.gz', emit: selected_variants
    path '*.selected.vcf.gz*'
    script:
    """
    pipeline.py export --settings ${sh(settings)} --vcf ${sh(vcf)} \
      --manifest ${sh(manifest)} --genes ${sh(genes)} --prefix ${sh(chrom)}
    """
}
process TEST_ENRICHMENT {
    label 'analysis'
    memory '8 GB'
    time '12h'
    tag "${table.simpleName}"
    input:
    path table
    path settings
    output:
    path '*.raw_tests.tsv.gz'
    script:
    """
    pipeline.py tests --settings ${sh(settings)} --tables ${sh(table)} --prefix ${sh(table.simpleName)}
    """
}
process ADJUST_MULTIPLE_TESTING {
    label 'analysis'
    cpus 1
    memory '16 GB'
    time '12h'
    publishDir "${params.outdir}/enrichment", mode:'copy'
    input:
    path tables
    path manifest
    path settings
    output:
    path '*.tsv.gz'
    path '*.json'
    script:
    """
    pipeline.py enrich --settings ${sh(settings)} --manifest ${sh(manifest)} \
      --tables ${tables.collect { tablePath -> sh(tablePath) }.join(' ')}
    """
}

process MERGE_ANNOTATION_TABLES {
    label 'analysis'
    tag "${kind}"
    cpus 1
    memory '8 GB'
    time '24h'
    publishDir "${params.outdir}/tables/genomewide", mode:'copy'
    input:
    tuple val(kind), path(table_files, stageAs:'tables??/*')
    output:
    path 'genomewide.*.tsv.gz', emit: merged
    path '*.summary.json', emit: summaries
    script:
    """
    python - ${sh(kind)} ${table_files.collect { annotationPath -> sh(annotationPath) }.join(' ')} <<'PY_MERGE'
#!/usr/bin/env python3
# Merge chromosome annotation TSVs with one header and bounded memory.
import sys
import gzip
import json
import os
import tempfile
from pathlib import Path

KINDS = ('all_transcripts', 'selected_transcripts', 'selected_variants')


def chromosome_key(path):
    chrom = path.name.split('.', 1)[0]
    chrom = chrom[3:] if chrom.lower().startswith('chr') else chrom
    if chrom.isdigit():
        return (0, int(chrom), path.name)
    rank = {'X': 23, 'Y': 24, 'M': 25, 'MT': 25}
    return (0, rank[chrom.upper()], path.name) if chrom.upper() in rank else (1, 0, path.name)


def merge_tables(inputs, output, kind, force=False):
    paths = sorted([Path(p).resolve() for p in inputs], key=chromosome_key)
    output = Path(output).resolve()
    summary_path = Path(str(output) + '.summary.json')
    if not paths:
        raise ValueError('No input tables supplied')
    if len(paths) != len(set(paths)):
        raise ValueError('An input table was supplied more than once')
    if output in paths:
        raise ValueError('Output cannot also be an input')
    for path in paths:
        if not path.is_file():
            raise ValueError(f'Input table missing: {path}')
    if not force and (output.exists() or summary_path.exists()):
        raise ValueError(f'Output exists: {output}; use --force to replace it')
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=output.name + '.', suffix='.tmp', dir=output.parent)
    os.close(fd)
    files = []
    header = None
    try:
        with gzip.open(temporary, 'wb', compresslevel=1) as out:
            for path in paths:
                with gzip.open(path, 'rb') as source:
                    observed = source.readline().rstrip(b'\\r\\n')
                    if not observed.startswith(b'CHROM\\tPOS\\t'):
                        raise ValueError(f'Missing or invalid TSV header: {path}')
                    if header is None:
                        header = observed
                        out.write(header + b'\\n')
                    elif observed != header:
                        raise ValueError(f'TSV headers differ: {path}')
                    count = 0
                    last_byte = b''
                    while True:
                        block = source.read(1024 * 1024)
                        if not block:
                            break
                        out.write(block)
                        count += block.count(b'\\n')
                        last_byte = block[-1:]
                    if last_byte and last_byte != b'\\n':
                        out.write(b'\\n')
                        count += 1
                    files.append({'file': str(path), 'rows': count})
        os.replace(temporary, output)
    finally:
        Path(temporary).unlink(missing_ok=True)
    summary = {
        'table_type': kind, 'output': str(output), 'input_files': len(files),
        'total_rows': sum(f['rows'] for f in files), 'files': files,
        'gene_list_restricted': kind != 'all_transcripts',
        'row_unit': 'variant' if kind == 'selected_variants' else 'variant-transcript annotation',
        'scope': 'Variants retained after preprocessing and configured input/region filters',
        'ordering': 'Chromosome filename order: numeric, X, Y, MT; row order preserved within each file',
    }
    summary_path.write_text(json.dumps(summary, indent=2) + '\\n')
    return summary


kind = sys.argv[1]
summary = merge_tables(sys.argv[2:], 'genomewide.' + kind + '.tsv.gz', kind)
print(f"Merged {summary['input_files']} files, {summary['total_rows']} rows: {summary['output']}")
PY_MERGE
    """
}

workflow {
    if (!params.vcfs) error 'Set --vcfs'
    if (!params.fasta) error 'Set --fasta'
    if (!params.skip_vep && !params.vep_cache) error 'Set --vep_cache'
    if (!(params.assembly in ['GRCh37','GRCh38'])) error 'assembly must be GRCh37 or GRCh38'
    if (params.window_size < 1) error 'window_size must be positive'
    // Optional local ClinVar snapshot. Both files are staged for offline VEP.
    def clinvarSetting = params.containsKey('clinvar_vcf') ? params.clinvar_vcf : null
    if (clinvarSetting && params.skip_vep) {
        error 'Custom ClinVar annotation requires skip_vep=false; preannotated reuse cannot refresh ClinVar'
    }
    if (clinvarSetting && clinvarSetting.toString().contains('://')) {
        error 'clinvar_vcf must be a local file path; download the VCF and .tbi before submitting the pipeline'
    }
    def clinvarVcf = clinvarSetting ? file(clinvarSetting, checkIfExists:true) : []
    def clinvarIndex = clinvarSetting ? file(clinvarSetting.toString() + '.tbi', checkIfExists:true) : []
    if (clinvarSetting && (!clinvarVcf.isFile() || !clinvarIndex.isFile())) {
        error 'clinvar_vcf and its matching .tbi must both be regular files'
    }
    def directory = file(params.outdir)
    directory.mkdirs()
    def settings = file("${directory}/resolved_settings.json")
    def settingsText = groovy.json.JsonOutput.prettyPrint(
        groovy.json.JsonOutput.toJson(params)
    ) + '\n'
    if (!settings.exists() || settings.text != settingsText) {
        settings.text = settingsText
    }    
    def fasta = file(params.fasta, checkIfExists:true)
    def fai = file(params.fasta + '.fai', checkIfExists:true)
    def samples = params.samples ? file(params.samples, checkIfExists:true) : []
    def populations = params.populations ? file(params.populations, checkIfExists:true) : []
    def bed = params.bed ? file(params.bed, checkIfExists:true) : []
    def genes = params.genes ? file(params.genes, checkIfExists:true) : []
    def cache = params.skip_vep ? [] : file(params.vep_cache, checkIfExists:true)
    def sources = channel.fromPath(params.vcfs, checkIfExists:true).collect().map { paths -> paths.sort { a,b -> a.toString() <=> b.toString() } }
    VALIDATE_INPUTS(sources, fasta, fai, samples, populations, bed, genes, settings)
    def meta = VALIDATE_INPUTS.out.meta.first()
    def manifest = meta.map { _ids, _groups, manifestPath, _bed, _genes -> manifestPath }
    def selectedGenes = meta.map { _ids, _groups, _manifest, _bed, genePath -> genePath }
    def shards = sources.flatMap { paths -> paths.withIndex().collect { p,i -> tuple(String.format('input%04d',i+1),p) } }
    PREPARE_VCFS(shards.combine(meta), fasta, fai, settings)
    FILL_TAGS(PREPARE_VCFS.out.combine(meta), settings)
    PLAN_WINDOWS(FILL_TAGS.out, settings)
    def chunks = PLAN_WINDOWS.out.flatMap { shard, vcf, idx, windows ->
        windows.readLines().findAll { line -> line }.withIndex().collect { line,i ->
            def x = line.split('\t')
            tuple(String.format('%s.w%06d',shard,i+1),x[0],x[1] as Long,x[2] as Long,vcf,idx)
        }
    }.ifEmpty { error 'No variants remain after preprocessing' }
    ANNOTATE_CHUNKS(chunks, fasta, fai, cache, clinvarVcf, clinvarIndex)
    CONCATENATE_CHUNKS(ANNOTATE_CHUNKS.out.data.groupTuple(), settings)
    if (params.concatenate_genome) {
        def genome = CONCATENATE_CHUNKS.out.map { _chrom, vcfPath, indexPath -> tuple(vcfPath,indexPath) }.collect(flat:false)
            .map{rows -> tuple(rows.collect { row -> row[0] },rows.collect { row -> row[1] })}
        CONCATENATE_CHROMOSOMES(genome, settings)
    }
    SELECT_GENES_AND_EXPORT(CONCATENATE_CHUNKS.out, manifest, selectedGenes, settings)
    def annotationTables = SELECT_GENES_AND_EXPORT.out.all_transcripts.collect()
        .map { allTranscriptFiles -> tuple('all_transcripts', allTranscriptFiles) }
        .mix(SELECT_GENES_AND_EXPORT.out.selected_transcripts.collect()
            .map { selectedTranscriptFiles -> tuple('selected_transcripts', selectedTranscriptFiles) })
        .mix(SELECT_GENES_AND_EXPORT.out.selected_variants.collect()
            .map { selectedVariantFiles -> tuple('selected_variants', selectedVariantFiles) })
    MERGE_ANNOTATION_TABLES(annotationTables)
    TEST_ENRICHMENT(SELECT_GENES_AND_EXPORT.out.counts, settings)
    ADJUST_MULTIPLE_TESTING(TEST_ENRICHMENT.out.collect(), manifest, settings)
}
