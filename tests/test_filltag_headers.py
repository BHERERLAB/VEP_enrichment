import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bin'))
from pipeline import filltags

@unittest.skipUnless(shutil.which('bcftools'),'requires bcftools + fill-tags plugin')
class FillTagHeaderTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.previous=Path.cwd();os.chdir(self.root)
    def tearDown(self):
        os.chdir(self.previous);self.tmp.cleanup()
    def prepare(self,stale=True,populations=False):
        header=pysam.VariantHeader();header.contigs.add('chr1',length=100)
        header.formats.add('GT',1,'String','Genotype')
        header.info.add('R2',1,'Float','Imputation quality')
        header.info.add('CSQ','.','String','VEP. Format: Allele|SYMBOL')
        header.add_sample('SAMPLE1');header.add_sample('SAMPLE2')
        if stale:
            header.info.add('F_MISSING','A','Float','Incompatible missingness cardinality')
            header.info.add('AF',1,'String','Incompatible frequency type')
            header.info.add('AN',1,'Float','Incompatible allele number type')
            header.info.add('AC_POP0001',1,'String','Stale population count')
        with pysam.VariantFile('source.vcf','w',header=header) as output:
            rec=output.new_record(contig='chr1',start=9,alleles=('A','C'))
            rec.samples['SAMPLE1']['GT']=(0,1);rec.samples['SAMPLE2']['GT']=(None,None)
            rec.info['R2']=.91;rec.info['CSQ']=('C|GENE1',)
            if stale:
                rec.info['F_MISSING']=(.7,);rec.info['AF']='stale';rec.info['AN']=999.;rec.info['AC_POP0001']='stale'
            output.write(rec)
        groups=[dict(id='ALL',label='ALL',suffix='',sample_count=2)]
        if populations:
            groups += [dict(id='POP0001',label='A',suffix='_POP0001',sample_count=1),dict(id='POP0002',label='B',suffix='_POP0002',sample_count=1)]
        Path('groups.json').write_text(json.dumps({'groups':groups}))
        Path('groups.tsv').write_text('SAMPLE1\tPOP0001\nSAMPLE2\tPOP0002\n' if populations else '')
        return SimpleNamespace(vcf='source.vcf',manifest='groups.json',groups='groups.tsv',prefix='test')
    def check_output(self):
        with pysam.VariantFile('test.counts.vcf.gz') as v:
            r=next(v)
            self.assertIn(v.header.info['F_MISSING'].number,(1,'.'))
            self.assertEqual(v.header.info['F_MISSING'].type,'Float')
            self.assertEqual(v.header.info['AC'].type,'Integer')
            self.assertEqual(v.header.info['AN'].type,'Integer')
            self.assertEqual(v.header.info['AF'].type,'Float')
            self.assertEqual(r.info['AC'],(1,));self.assertEqual(r.info['AN'],2)
            missing=r.info['F_MISSING'];missing=missing[0] if isinstance(missing,tuple) else missing
            self.assertAlmostEqual(missing,.5)
            self.assertAlmostEqual(r.info['R2'],.91,places=5)
            self.assertEqual(r.info['CSQ'],('C|GENE1',))
            self.assertEqual(r.samples['SAMPLE1']['GT'],(0,1))
            return r
    def test_conflicting_definitions_recreated(self):
        args=self.prepare(stale=True)
        filltags(args,{'remove_zero_ac':True,'site_filter':''})
        self.check_output()
    def test_population_counts_recreated(self):
        args=self.prepare(stale=True,populations=True)
        filltags(args,{'remove_zero_ac':True,'site_filter':''})
        rec=self.check_output()
        self.assertEqual(rec.info['AC_POP0001'],(1,))
        self.assertEqual(rec.info['AN_POP0001'],2)
        self.assertEqual(rec.info['AN_POP0002'],0)
    def test_no_previous_computed_tags(self):
        args=self.prepare(stale=False)
        filltags(args,{'remove_zero_ac':True,'site_filter':''})
        self.check_output()

if __name__=='__main__':unittest.main()
