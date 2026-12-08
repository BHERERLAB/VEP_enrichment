import csv
import gzip
import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bin"))
from pipeline import bh_update, compute_test, count, reference_counts_from_csq
from vcf_to_tsv import annotations, format_info
import pysam
from scipy.stats import false_discovery_control

class CoreTests(unittest.TestCase):
    def test_csq_counts_deduplicate_transcripts(self):
        mapping={"ac":"source_AC", "an":"source_AN"}
        annotations=[{"source_AC":"0", "source_AN":"10000"}]*3
        self.assertEqual(reference_counts_from_csq(annotations,mapping),{"ac":0,"an":10000})
    def test_csq_missing_remains_missing(self):
        self.assertEqual(reference_counts_from_csq([{}, {"src":""}],{"ac":"src"}),{"ac":None})
    def test_csq_conflicting_counts_fail(self):
        with self.assertRaisesRegex(ValueError,"Conflicting"):
            reference_counts_from_csq([{"src":"1"},{"src":"2"}],{"ac":"src"})

    def test_bh_ties_and_missing(self):
        db=sqlite3.connect(":memory:")
        db.execute("CREATE TABLE results(id INTEGER PRIMARY KEY,p REAL,q_within_population REAL)")
        values=[.01,.04,.01,.5,None]
        db.executemany("INSERT INTO results(p) VALUES (?)",[(x,) for x in values])
        self.assertEqual(bh_update(db,"1=1",(),"q_within_population"),4)
        observed=[r[0] for r in db.execute("SELECT q_within_population FROM results WHERE p IS NOT NULL ORDER BY id")]
        expected=false_discovery_control([x for x in values if x is not None])
        for a,b in zip(observed,expected): self.assertAlmostEqual(a,b)
        self.assertIsNone(db.execute("SELECT q_within_population FROM results WHERE p IS NULL").fetchone()[0])
    def test_zero_and_missing_reference(self):
        estimate=compute_test(3,4,0,10000,"greater",.95,1)
        self.assertEqual(estimate["test_status"],"tested")
        self.assertEqual(estimate["OR"],float("inf"))
        self.assertGreater(estimate["CI_low"],1)
        self.assertEqual(compute_test(3,4,None,None,"greater",.95,1)["test_status"],"missing_reference_counts")
        self.assertEqual(compute_test(0,4,0,10000,"greater",.95,1)["test_status"],"uninformative_table")
    def test_actual_denominator(self):
        # Same ALT count, different called AN: missing genotypes must change the test.
        one=compute_test(1,2,1,1000,"greater",.95,1)
        two=compute_test(1,200,1,1000,"greater",.95,1)
        self.assertLess(one["p_value"],two["p_value"])
    def test_invalid_counts(self):
        for value in ["-1","1.5"]:
            with self.assertRaises(ValueError): count(value)
        with self.assertRaises(ValueError):
            compute_test(5,4,0,1000,"greater",.95,1)
    def test_info_header_cardinality(self):
        h=pysam.VariantHeader()
        h.contigs.add("chr1",length=100)
        h.info.add("A_FIELD","A","Integer","Allele values")
        h.info.add("R_FIELD","R","Integer","Ref and ALT values")
        h.info.add("VECTOR",".","Integer","Non-allele vector")
        r=h.new_record(contig="chr1",start=9,alleles=("A","C","G"))
        r.info["A_FIELD"]=(7,8);r.info["R_FIELD"]=(10,11,12);r.info["VECTOR"]=(20,30)
        self.assertEqual(format_info(r,"A_FIELD",1),"8")
        self.assertEqual(format_info(r,"R_FIELD",1),"12")
        self.assertEqual(format_info(r,"VECTOR",1),"20,30")
        self.assertEqual(format_info(r,"MISSING",0),"NA")

if __name__=="__main__":
    unittest.main()
