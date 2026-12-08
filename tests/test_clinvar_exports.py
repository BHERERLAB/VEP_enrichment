import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import pysam
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import pipeline as p
from vcf_to_tsv import CLINVAR_FIELDS


def read_rows(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)


class ClinVarExportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.previous = Path.cwd()
        os.chdir(self.temp.name)
        Path('genes.txt').write_text('GENE1\n')
        Path('groups.json').write_text(json.dumps({'groups': [
            {'id': 'ALL', 'label': 'ALL', 'suffix': '', 'sample_count': 100}]}))
        self.params = dict(reference_csq_fields={x: x for x in p.REFERENCE_FIELDS},
                           info_cols=['AC','AN','AF','NS'], alternative='two-sided',
                           confidence=.95, min_reference_an=1, cluster_fdr='global', alpha=.05,
                           clinvar_vcf='/offline/clinvar_20261129.vcf.gz')

    def tearDown(self):
        os.chdir(self.previous)
        self.temp.cleanup()

    def create_input(self, clinvar=True, multiallelic=False):
        keys = ['Allele','Consequence','SYMBOL','Feature','ALLELE_NUM','CLIN_SIG'] + p.REFERENCE_FIELDS
        if clinvar:
            keys += CLINVAR_FIELDS
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=1000)
        for key, number, typ in [('AC','A','Integer'),('AN',1,'Integer'),('AF','A','Float'),('NS',1,'Integer')]:
            header.info.add(key, number, typ, key)
        header.info.add('CSQ','.', 'String', 'VEP. Format: '+'|'.join(keys))
        custom = ['12345&67890','Pathogenic&Likely_pathogenic',
                  'criteria_provided&_multiple_submitters&_no_conflicts','Disease_A&Disease_B']
        with pysam.VariantFile('input.vcf','w',header=header) as out:
            for i, gene in enumerate(['GENE1','GENE1','OTHER']):
                alts = ('A','C','G') if multiallelic else ('A','C')
                rec = out.new_record(contig='chr1',start=9+i,alleles=alts)
                rec.info.update(dict(AC=(20,1) if multiallelic else (20,),AN=200,
                                     AF=(.1,.005) if multiallelic else (.1,),NS=100))
                refs = ['9&1545','104102&59576','8&1386','94200&53556'] if i==1 else ['1','2000','1','1800']
                first = ['C','missense_variant&splice_region_variant',gene,'ENST1','1','benign'] + refs
                second = first.copy(); second[3] = 'ENST2'
                if clinvar:
                    first += custom if i != 1 else ['','','','']
                    second += custom if i != 1 else ['','','','']
                anns = ['|'.join(first), '|'.join(second)]
                if multiallelic:
                    other = ['G','synonymous_variant',gene,'ENST3','2','uncertain_significance']+['1','2000','1','1800']
                    if clinvar:
                        other += ['99999','Benign','reviewed_by_expert_panel','Disease_C']
                    anns.append('|'.join(other))
                rec.info['CSQ'] = tuple(anns)
                out.write(rec)
        return custom

    def export(self):
        p.export(SimpleNamespace(vcf='input.vcf',manifest='groups.json',genes='genes.txt',prefix='out'),self.params)

    def test_pipeline_annotation_counts_tests_and_enrichment(self):
        expected = self.create_input()
        self.export()
        for suffix, number in [('all_transcripts',6),('selected_transcripts',4),('selected_variants',2),('counts_for_tests',2)]:
            header, rows = read_rows('out.'+suffix+'.tsv.gz')
            self.assertEqual(len(rows),number)
            self.assertEqual(len(header),len(set(header)))
            self.assertEqual([rows[0][f] for f in CLINVAR_FIELDS],expected)
            missing = next(r for r in rows if r['POS']=='11')
            self.assertTrue(all(missing[f]=='NA' for f in CLINVAR_FIELDS))
            if suffix.endswith('transcripts'):
                self.assertEqual(rows[0]['CLIN_SIG'],'benign')
        p.test_rows(SimpleNamespace(tables=['out.counts_for_tests.tsv.gz'],prefix='out'),self.params)
        p.enrich(SimpleNamespace(manifest='groups.json',tables=['out.raw_tests.tsv.gz']),self.params)
        for reference in p.COMPARISONS:
            header, rows = read_rows('overall.'+reference+'.tsv.gz')
            self.assertEqual([rows[0][f] for f in CLINVAR_FIELDS],expected)
            self.assertEqual(rows[0]['test_status'],'tested')
            direct = p.compute_test(20,200,1,2000 if reference=='NFE' else 1800,'two-sided',.95,1)
            self.assertAlmostEqual(float(rows[0]['p_value']),direct['p_value'])
            self.assertEqual(rows[1]['test_status'],'ambiguous_reference_counts')
            self.assertEqual(rows[1]['enriched'],'False')
            self.assertEqual(rows[1]['depleted'],'False')

    def test_optional_absent_columns_and_requested_missing_error(self):
        self.create_input(clinvar=False)
        with self.assertRaisesRegex(ValueError,'missing requested custom ClinVar fields'):
            self.export()
        self.params['clinvar_vcf'] = None
        self.export()
        for suffix in ['all_transcripts','selected_transcripts','selected_variants','counts_for_tests']:
            header, rows = read_rows('out.'+suffix+'.tsv.gz')
            self.assertTrue(all(f in header for f in CLINVAR_FIELDS))
            self.assertTrue(all(row[f]=='NA' for row in rows for f in CLINVAR_FIELDS))

    def test_standalone_allele_specific_export(self):
        custom = self.create_input(multiallelic=True)
        script = Path(p.__file__).with_name('vcf_to_tsv.py')
        subprocess.run([sys.executable,str(script),'-i','input.vcf','-o','standalone.tsv.gz'],check=True)
        header, rows = read_rows('standalone.tsv.gz')
        c_rows = [r for r in rows if r['POS']=='10' and r['ALT']=='C']
        g_rows = [r for r in rows if r['POS']=='10' and r['ALT']=='G']
        self.assertEqual(len(c_rows),2)
        self.assertEqual(len(g_rows),1)
        self.assertEqual([c_rows[0][f] for f in CLINVAR_FIELDS],custom)
        self.assertEqual(g_rows[0]['ClinVar'],'99999')
        self.assertEqual(g_rows[0]['ClinVar_CLNSIG'],'Benign')

    def test_distinct_values_are_retained_once_at_variant_level(self):
        self.create_input()
        text = Path('input.vcf').read_text()
        # One transcript has a different custom classification; keep both raw
        # values without inventing a consensus classification.
        line = text.splitlines()
        for i, value in enumerate(line):
            if not value.startswith('#') and value.split('\t')[1]=='10':
                records = value.split('CSQ=',1)
                before, sep, after = records[1].partition(',')
                after = after.replace('Pathogenic&Likely_pathogenic','Uncertain_significance',1)
                line[i] = records[0]+'CSQ='+before+sep+after
        Path('input.vcf').write_text('\n'.join(line)+'\n')
        self.export()
        _, rows = read_rows('out.selected_variants.tsv.gz')
        self.assertEqual(rows[0]['ClinVar'],'12345&67890')
        self.assertEqual(rows[0]['ClinVar_CLNSIG'],'Pathogenic&Likely_pathogenic;Uncertain_significance')


if __name__=='__main__':
    unittest.main()
