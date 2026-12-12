import gzip,unittest
from icd_geo_matrix_pilot import inspect,matrix_url,effect,outcome_groups

class MatrixPilot(unittest.TestCase):
    def fixture(self,duplicate=False,bad_group=False):
        samples=["GSM"+str(i) for i in range(1,23)]
        groups=[1]*10+[4]*4+[5]*8
        if bad_group:groups[0]=2
        lines=["!Sample_geo_accession\t"+"\t".join(samples),
            "!Sample_title\t"+"\t".join("S-"+str(i) for i in range(1,23)),
            "!Sample_platform_id\t"+"\t".join(["GPL10558"]*22),
            "!Sample_characteristics_ch1\t"+"\t".join("neurological outcome (cerebral performance category): CPC"+str(g) for g in groups),
            "!series_matrix_table_begin","ID_REF\t"+"\t".join(samples)]
        data="probe1\t"+"\t".join(str(x) for x in list(range(10))+list(range(12,24)))
        lines.extend([data,"probe2\t"+"\t".join(["NA"]+["1"]*21)])
        if duplicate:lines.append(data)
        lines.append("!series_matrix_table_end")
        return gzip.compress(("\n".join(lines)+"\n").encode())
    def test_readout(self):
        s,e=inspect(self.fixture(),"GSE92696",22)
        self.assertEqual(s["status"],"matrix_inspected")
        self.assertEqual(s["outcome_CPC_counts"],{1:10,4:4,5:8})
        self.assertEqual(s["unique_probe_rows"],2)
        self.assertEqual(s["complete_numeric_probes"],1)
        self.assertEqual(len(e),1)
        self.assertGreater(e[0]["hedges_g_poor_minus_good"],0)
        self.assertEqual(s["validated_novelty"],0)
    def test_hold_on_group_difference(self):
        s,e=inspect(self.fixture(bad_group=True),"GSE92696",22)
        self.assertEqual(e,[])
        self.assertEqual(s["outcome_pilot_gate"],"CPC_counts_differ_from_source")
    def test_hold_on_duplicate_probe(self):
        s,e=inspect(self.fixture(duplicate=True),"GSE92696",22)
        self.assertEqual(s["status"],"matrix_review_required")
        self.assertEqual(e,[])
    def test_exact_source_urls(self):
        self.assertEqual(matrix_url("GSE92696"),"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92696/matrix/GSE92696_series_matrix.txt.gz")
        with self.assertRaises(ValueError):matrix_url("GSE1")
