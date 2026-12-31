import tempfile
from pathlib import Path
import unittest
from countguard import load_inputs, summarize, transformed, pca, main

class CountGuardTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=Path(self.tmp.name)
        self.c=self.root/"counts.csv"; self.m=self.root/"metadata.csv"
        self.c.write_text("gene_id,A,B,C\ng1,9,5,0\ng2,3,4,0\ng3,1,0,0\n")
        self.m.write_text("sample_id,condition\nC,treated\nB,control\nA,control\n")
    def tearDown(self):
        self.tmp.cleanup()
    def test_alignment_and_zero_library(self):
        c,m=load_inputs(self.c,self.m)
        self.assertEqual(list(m.index),["A","B","C"])
        s=summarize(c,m)
        self.assertEqual(s.library_size.tolist(),[13,9,0])
        self.assertIn("ZERO_LIBRARY",s.flag.iloc[2])
        self.assertEqual(list(transformed(c)),["A","B"])
        self.assertIsNone(pca(transformed(c)))
    def test_duplicate_sample_header(self):
        self.c.write_text("gene_id,A,A\ng1,5,8\n")
        with self.assertRaisesRegex(ValueError,"duplicate column"):
            load_inputs(self.c,self.m)
    def test_missing_metadata(self):
        self.m.write_text("sample_id,condition\nA,control\nB,control\n")
        with self.assertRaisesRegex(ValueError,"Sample mismatch"):
            load_inputs(self.c,self.m)
    def test_invalid_counts(self):
        for val in ["-1","2.5","","NaN","inf"]:
            with self.subTest(value=val):
                self.c.write_text(f"gene_id,A,B,C\ng1,{val},5,3\n")
                with self.assertRaisesRegex(ValueError,"finite, nonnegative integers"):
                    load_inputs(self.c,self.m)
    def test_duplicate_genes(self):
        self.c.write_text("gene_id,A,B,C\ng1,1,2,3\ng1,3,4,5\n")
        with self.assertRaisesRegex(ValueError,"duplicate identifier"):
            load_inputs(self.c,self.m)
    def test_negative_threshold(self):
        c,m=load_inputs(self.c,self.m)
        with self.assertRaises(ValueError):
            summarize(c,m,-.1)
    def test_demo_cli(self):
        demo=Path(__file__).resolve().parents[1]/"example"
        out=self.root/"report"
        self.assertEqual(main(["--counts",str(demo/"counts.csv"),"--metadata",str(demo/"metadata.csv"),"--out",str(out)]),0)
        self.assertIn("TRT_low,treated,871,251,0.3725,LOW_RELATIVE_DEPTH",(out/"sample_qc.csv").read_text())
        self.assertIn("<h2>PCA</h2>",(out/"report.html").read_text())
        self.assertTrue((out/"run_info.json").exists())

if __name__=="__main__":
    unittest.main()
