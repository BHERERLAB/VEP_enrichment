import sys
import csv
import gzip
import json
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import pysam
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import pipeline as p


def rows(path):
    with gzip.open(path, 'rt') as f:
        return list(csv.DictReader(f, delimiter='\t'))


class AmbiguousCountsTests(unittest.TestCase):
    def test_transcript_duplicates_and_conflicts(self):
        mapping = {'ac': 'src'}
        self.assertEqual(p.reference_counts_from_csq([{'src': '9'}] * 3, mapping), {'ac': 9})
        self.assertEqual(p.reference_counts_from_csq([{}, {'src': '.'}], mapping), {'ac': None})
        self.assertEqual(p.reference_counts_from_csq([{'src': '9'}, {'src': '1545'}], mapping),
                         {'ac': '1545&9'})
        for raw in ['9&1545', '9&9', '9&.', '&9']:
            self.assertEqual(p.reference_counts_from_csq([{'src': raw}] * 3, mapping), {'ac': raw})
        for raw in ['-1', '1.5', 'abc']:
            with self.assertRaises(ValueError):
                p.reference_counts_from_csq([{'src': raw}], mapping)

    def test_export_tests_and_fdr(self):
        previous = Path.cwd()
        with tempfile.TemporaryDirectory() as temp:
            os.chdir(temp)
            try:
                self.check_pipeline()
            finally:
                os.chdir(previous)

    def check_pipeline(self):
        keys = ['Allele', 'Consequence', 'SYMBOL', 'Existing_variation'] + p.REFERENCE_FIELDS
        h = pysam.VariantHeader()
        h.contigs.add('chr15', length=30000000)
        for key, typ in [('AC', 'Integer'), ('AN', 'Integer'), ('AF', 'Float'), ('NS', 'Integer')]:
            h.info.add(key, 1, typ, key)
        h.info.add('CSQ', '.', 'String', 'VEP. Format: ' + '|'.join(keys))
        # Both references ambiguous, only NFE ambiguous, valid text &, missing,
        # valid zero count, and conflicting scalar counts across transcripts.
        fixtures = [
            ['9&1545', '104102&59576', '8&1386', '94200&53556'],
            ['9&1545', '104102', '8', '94200'],
            ['9', '104102', '8', '94200'],
            ['', '', '', ''],
            ['0', '104102', '0', '94200'],
            ['9', '104102', '8', '94200'],
        ]
        with pysam.VariantFile('input.vcf', 'w', header=h) as out:
            for i, counts in enumerate(fixtures):
                rec = out.new_record(contig='chr15', start=22432005+i, alleles=('C', 'T'))
                rec.info.update(dict(AC=39, AN=3324, AF=39/3324, NS=1662))
                ann = '|'.join(['T', 'missense_variant&splice_region_variant',
                                'GOLGA8EP', 'rs762124415&rs144396856'] + counts)
                rec.info['CSQ'] = (ann,) * 3
                if i == 5:
                    other = '|'.join(['T', 'missense_variant', 'GOLGA8EP', 'rs123'] +
                                     ['10', '104102', '8', '94200'])
                    rec.info['CSQ'] = (ann, other)
                out.write(rec)
        Path('genes.txt').write_text('')
        Path('groups.json').write_text(json.dumps({'groups': [
            {'id': 'ALL', 'label': 'ALL', 'suffix': '', 'sample_count': 1662}]}))
        settings = dict(reference_csq_fields={x: x for x in p.REFERENCE_FIELDS},
                        info_cols=['AC', 'AN', 'AF', 'NS'], alternative='greater',
                        confidence=.95, min_reference_an=1, cluster_fdr='global', alpha=.05)
        p.export(SimpleNamespace(manifest='groups.json', genes='genes.txt',
                                 vcf='input.vcf', prefix='out'), settings)
        variants = rows('out.selected_variants.tsv.gz')
        self.assertEqual(len(variants), 6)
        self.assertEqual(variants[0]['AC'], '39')
        self.assertEqual(variants[0][p.REFERENCE_FIELDS[0]], '9&1545')
        self.assertNotEqual(variants[0]['gnomad_ambiguous_count_fields'], 'NA')
        self.assertEqual(variants[2]['gnomad_ambiguous_count_fields'], 'NA')
        transcripts = rows('out.selected_transcripts.tsv.gz')
        self.assertEqual(transcripts[0]['Existing_variation'], 'rs762124415&rs144396856')
        self.assertEqual(transcripts[0]['Consequence'], 'missense_variant&splice_region_variant')
        self.assertEqual(transcripts[0][p.REFERENCE_FIELDS[0]], '9&1545')
        with pysam.VariantFile('out.selected.vcf.gz') as v:
            retained = list(v)
        self.assertEqual(len(retained), 6)
        self.assertEqual(tuple(retained[0].info['GNOMAD_AMBIGUOUS_COUNTS']), tuple(p.REFERENCE_FIELDS))
        self.assertEqual(retained[0].info['AC'], 39)
        self.assertEqual(retained[0].info['CSQ'][0].split('|')[-4:], fixtures[0])
        self.assertNotIn('GNOMAD_AMBIGUOUS_COUNTS', retained[2].info)
        p.test_rows(SimpleNamespace(tables=['out.counts_for_tests.tsv.gz'], prefix='out'), settings)
        tests = rows('out.raw_tests.tsv.gz')
        self.assertEqual([r['test_status'] for r in tests], [
            'ambiguous_reference_counts', 'ambiguous_reference_counts',
            'ambiguous_reference_counts', 'tested', 'tested', 'tested',
            'missing_reference_counts', 'missing_reference_counts',
            'tested', 'tested', 'ambiguous_reference_counts', 'tested'])
        p.enrich(SimpleNamespace(manifest='groups.json', tables=['out.raw_tests.tsv.gz']), settings)
        summary = json.loads(Path('enrichment.summary.json').read_text())
        self.assertEqual(summary['selected_variants'], 6)
        self.assertEqual(summary['test_families']['NFE:ALL'], 2)
        self.assertEqual(summary['test_families']['NFE_non_cancer:ALL'], 4)
        nfe = rows('overall.NFE.tsv.gz')
        for i in [0, 1, 5]:
            self.assertEqual(nfe[i]['test_status'], 'ambiguous_reference_counts')
            for key in ['p_value', 'q_value', 'OR', 'reference_AC', 'reference_AN']:
                self.assertEqual(nfe[i][key], 'NA')
            self.assertEqual(nfe[i]['enriched'], 'False')
        self.assertEqual(nfe[0][p.REFERENCE_FIELDS[0]], '9&1545')


if __name__ == '__main__':
    unittest.main()
