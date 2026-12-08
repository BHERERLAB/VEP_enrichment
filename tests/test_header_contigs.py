import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bin'))
from pipeline import validate, windows

class HeaderContigTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        self.old=Path.cwd();os.chdir(self.root)
        Path('ref.fa').write_text('>chr1\n'+'A'*100+'\n');pysam.faidx('ref.fa')
        self.params=dict(alternative='greater',cluster_fdr='global',alpha=.05,confidence=.95,min_reference_an=1)
    def tearDown(self):
        os.chdir(self.old);self.temp.cleanup()
    def create_vcf(self,chrom):
        header=pysam.VariantHeader();header.contigs.add(chrom,length=100);header.contigs.add('chrEBV',length=100)
        header.formats.add('GT',1,'String','Genotype');header.add_sample('S1')
        with pysam.VariantFile('chr1.vcf','w',header=header) as out:
            rec=out.new_record(contig=chrom,start=9,alleles=('A','C'));rec.samples['S1']['GT']=(0,1);out.write(rec)
        return SimpleNamespace(fasta='ref.fa',vcfs=['chr1.vcf'],samples=None,populations=None,bed=None,genes=None)
    def add_hla_header(self):
        p=Path('chr1.vcf')
        text=p.read_text().replace('#CHROM', '##contig=<ID=HLA-A*01:01:01:01,length=100>\n#CHROM')
        p.write_text(text)
    @patch('pipeline.subprocess.check_output',return_value='bcftools 1.21\n')
    def test_unused_hla_header_allowed(self,_version):
        args=self.create_vcf('chr1');self.add_hla_header()
        validate(args,self.params)
        self.assertIn('HLA-A*01:01:01:01',json.loads(Path('validation.json').read_text())['header_contigs_not_in_fasta'])
    @patch('pipeline.subprocess.check_output',return_value='bcftools 1.21\n')
    def test_unused_hla_header_in_fasta_also_allowed(self,_version):
        args=self.create_vcf('chr1');self.add_hla_header()
        Path('ref.fa').write_text('>chr1\n'+'A'*100+'\n>HLA-A*01:01:01:01\n'+'A'*100+'\n')
        pysam.faidx('ref.fa');validate(args,self.params)
        self.assertEqual(json.loads(Path('validation.json').read_text())['selected_sample_count'],1)
    def test_windows_ignore_unused_hla_header(self):
        self.create_vcf('chr1');self.add_hla_header()
        windows(SimpleNamespace(vcf='chr1.vcf'),{'window_size':20})
        self.assertEqual(Path('windows.tsv').read_text(),'chr1\t1\t20\n')
    def test_windows_reject_actual_unsupported_contig(self):
        self.create_vcf('HLA-A*01:01:01:01')
        with self.assertRaisesRegex(ValueError,'retained variant records'):
            windows(SimpleNamespace(vcf='chr1.vcf'),{'window_size':20})
    @patch('pipeline.subprocess.check_output',return_value='bcftools 1.21\n')
    def test_unused_header_contig_allowed(self,_version):
        args=self.create_vcf('chr1');validate(args,self.params)
        metadata=json.loads(Path('validation.json').read_text())
        self.assertEqual(metadata['header_contigs_not_in_fasta'],['chrEBV'])
        self.assertEqual(metadata['selected_sample_count'],1)
    @patch('pipeline.subprocess.check_output',return_value='bcftools 1.21\n')
    def test_no_matching_contig_names_fails(self,_version):
        args=self.create_vcf('1')
        with self.assertRaisesRegex(ValueError,'share no contig'):
            validate(args,self.params)
    @patch('pipeline.subprocess.check_output',return_value='bcftools 1.21\n')
    def test_bed_still_requires_fasta_contig(self,_version):
        args=self.create_vcf('chr1');Path('supplied.bed').write_text('chrEBV\t0\t10\n');args.bed='supplied.bed'
        with self.assertRaisesRegex(ValueError,'Invalid BED'):
            validate(args,self.params)

if __name__=='__main__':unittest.main()
