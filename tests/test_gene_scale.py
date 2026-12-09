import unittest,tempfile,pathlib,gzip,io
from gene_scale.scale import catalog,partition_links,tier,iter_batches
class ScaleTests(unittest.TestCase):
    def test_catalog_nested_and_exclusions(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"h.tsv"
            p.write_text("hgnc_id\tsymbol\tstatus\tlocus_group\tentrez_id\tensembl_gene_id\tgene_group\n"+"\n".join(f"HGNC:{i}\tG{i}\tApproved\tprotein-coding gene\t{i}\tENSG{i}\tGroup" for i in range(1,8))+"\n",encoding="utf-8")
            pilot=[{"symbol":"G3","taxid":9606,"tags":["pilot"]}]
            a,_=catalog(p,pilot,3)
            b,_=catalog(p,pilot,6)
            self.assertEqual(a,b[:3])
            self.assertEqual(a[0]["symbol"],"G3")
            self.assertEqual(a[0]["tags"],["pilot"])
    def test_previous_symbol(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"h.tsv"
            p.write_text("hgnc_id\tsymbol\tstatus\tlocus_group\tentrez_id\tensembl_gene_id\tgene_group\tprev_symbol\nHGNC:1\tRIGI\tApproved\tprotein-coding gene\t23586\tENSG1\tGroup\tDDX58\n",encoding="utf-8")
            rows,_=catalog(p,[{"symbol":"DDX58","taxid":9606,"tags":["innate_immunity"]}],1)
            self.assertEqual(rows[0]["symbol"],"RIGI")
            self.assertEqual(rows[0]["input_symbol"],"DDX58")
            self.assertEqual(rows[0]["symbol_mapping"],"unique_previous_symbol")
    def test_bulk_species(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"x.gz"
            with gzip.open(p,"wt",encoding="ascii") as f:
                f.write("#tax_id\tGeneID\tPubMed_ID\n9606\t1\t123\n10090\t1\t456\n9606\t2\t789\n")
            buf=io.StringIO()
            self.assertEqual(partition_links(p,{"1":0},[buf]),1)
            self.assertEqual(buf.getvalue(),"1\t123\n")
    def test_evidence(self):
        self.assertEqual(tier({"evidence":"IMP","qualifier":"NOT|involved_in"}),"negative_annotation")
        self.assertEqual(tier({"evidence":"IMP"}),"experimental_annotation")
        self.assertEqual(tier({"evidence":"HDA"}),"high_throughput_annotation")
        self.assertEqual(tier({"evidence":"IEA"}),"electronic_annotation")
    def test_batch(self):
        self.assertEqual(list(iter_batches(range(5),2)),[[0,1],[2,3],[4]])
if __name__=="__main__": unittest.main()
