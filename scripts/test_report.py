import unittest
from report import render

class ReportTests(unittest.TestCase):
    samples = [dict(line=str(i),group=g,counts=20) for i in range(4) for g in ("trt","untrt")]
    def test_thresholds(self):
        rows = [dict(gene="<example>",padj=q,log2FoldChange=f) for q,f in
                [(.049,1),(.001,-1),(.05,2),("NA",3),(.01,.99)]]
        result=render(self.samples,rows)
        self.assertIn("1 higher &nbsp; 1 lower",result)
        self.assertIn("&lt;example&gt;",result)
        self.assertIn("4 of 5",result)
    def test_missing_pair(self):
        with self.assertRaises(ValueError):
            render(self.samples[:-1],[])
    def test_no_hits(self):
        self.assertIn("No genes passed",render(self.samples,[]))

if __name__=="__main__":
    unittest.main()
