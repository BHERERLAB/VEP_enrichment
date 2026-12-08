import sys
import csv
import gzip
import json
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import pipeline as p


def read_table(path):
    with gzip.open(path, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)


class DepletionTests(unittest.TestCase):
    def run_analysis(self, alternative, fdr):
        groups = [{'id': 'ALL', 'label': 'ALL'},
                  {'id': 'POP0001', 'label': 'Group1'},
                  {'id': 'POP0002', 'label': 'Group2'}]
        Path('groups.json').write_text(json.dumps({'groups': groups}))
        examples = [('enriched', 100, 200, 1, 2000),
                    ('depleted', 1, 200, 1000, 2000),
                    ('equal', 20, 200, 200, 2000),
                    ('zero_alt', 0, 200, 1000, 2000),
                    ('missing', 1, 200, None, None),
                    ('ambiguous', 1, 200, '9&1545', '104102&59576'),
                    ('no_calls', None, 0, 1000, 2000)]
        with gzip.open('counts.tsv.gz', 'wt') as out:
            writer = csv.DictWriter(out, fieldnames=p.COUNT_COLUMNS, delimiter='\t')
            writer.writeheader()
            for group in groups:
                for i, (name, ac, an, rac, ran) in enumerate(examples):
                    row = dict.fromkeys(p.COUNT_COLUMNS, 'NA')
                    row.update(CHROM='chr1', POS=str(i+1), ID=name, REF='A', ALT='C',
                               SYMBOL='GENE1', Consequence='missense_variant',
                               population_id=group['id'], population=group['label'], sample_count='100',
                               AC=p.display(ac), AN=p.display(an), NS='100')
                    for acfield, anfield in p.COMPARISONS.values():
                        row[acfield], row[anfield] = p.display(rac), p.display(ran)
                    writer.writerow(row)
        settings = dict(alternative=alternative, cluster_fdr=fdr, alpha=.05,
                        confidence=.95, min_reference_an=1)
        p.test_rows(SimpleNamespace(prefix='analysis', tables=['counts.tsv.gz']), settings)
        p.enrich(SimpleNamespace(manifest='groups.json', tables=['analysis.raw_tests.tsv.gz']), settings)
        summary = json.loads(Path('enrichment.summary.json').read_text())
        two_sided = alternative == 'two-sided'
        self.assertEqual('depleted_counts' in summary, two_sided)
        self.assertEqual('depleted' in summary, two_sided)
        for family in ['overall', 'clusters']:
            for reference in p.COMPARISONS:
                header, rows = read_table(f'{family}.{reference}.tsv.gz')
                self.assertEqual('depleted' in header, two_sided)
                n_depleted = n_enriched = 0
                for row in rows:
                    eligible = row['test_status'] == 'tested' and row['q_value'] != 'NA'
                    significant = eligible and float(row['q_value']) <= .05
                    enriched = significant and float(row['OR']) > 1
                    self.assertEqual(row['enriched'], str(enriched))
                    n_enriched += enriched
                    if two_sided:
                        depleted = significant and float(row['OR']) < 1
                        self.assertEqual(row['depleted'], str(depleted))
                        self.assertFalse(depleted and enriched)
                        n_depleted += depleted
                    if row['ID'] in ['missing', 'ambiguous', 'no_calls']:
                        self.assertEqual(row['enriched'], 'False')
                        if two_sided:
                            self.assertEqual(row['depleted'], 'False')
                    if row['ID'] in ['depleted', 'zero_alt'] and two_sided:
                        self.assertEqual(row['depleted'], 'True')
                    if row['ID'] == 'enriched':
                        self.assertEqual(row['enriched'], 'True')
                self.assertEqual(summary['enriched_counts'][family+':'+reference], n_enriched)
                if two_sided:
                    self.assertEqual(summary['depleted_counts'][family+':'+reference], n_depleted)

    def test_both_alternatives_and_fdr_scopes(self):
        previous = Path.cwd()
        try:
            for alternative in ['greater', 'two-sided']:
                for fdr in ['global', 'within_population']:
                    with self.subTest(alternative=alternative, fdr=fdr), tempfile.TemporaryDirectory() as t:
                        os.chdir(t)
                        self.run_analysis(alternative, fdr)
                        os.chdir(previous)
        finally:
            os.chdir(previous)


if __name__ == '__main__':
    unittest.main()
