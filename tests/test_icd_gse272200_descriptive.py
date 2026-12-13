import unittest
from icd_gse272200_descriptive import summarize,REGIONS,GENES

class DescriptiveTests(unittest.TestCase):
    def test_group_and_regions(self):
        m={};x={}
        for g,d,v in [("CON","a",2.0),("OCD","b",1.0)]:
            for r in REGIONS:
                i=d+r
                m[i]={"subject id":d,"nucleus":r,"diagnosis group":g,"subject pair":"1"}
                x[i]={k:v for k in GENES}
        s=summarize(m,x)
        self.assertEqual(s["samples"],8)
        self.assertEqual(s["donors_by_group"],{"CON":1,"OCD":1})
        self.assertEqual(s["complete_four_region_donors"],{"CON":1,"OCD":1})
        self.assertEqual(s["gene_results"]["GAD1"]["complete_four_region_donor_average"]["difference_ocd_minus_control"],-1)
        self.assertFalse(s["gene_results"]["KCNN3"]["complete_four_region_donor_average"]["direction_agrees_with_published_qpcr"])
        self.assertFalse(s["independent_validation"])
        m["bVA"]["subject pair"]="2"
        s=summarize(m,x)
        self.assertEqual(s["donors_multiple_pair_labels"],1)
        self.assertFalse(s["published_analysis_cohort_verified"])
    def test_repeated_donor_region_fail_closed(self):
        m={r:{"subject id":"a","nucleus":"VA","diagnosis group":"CON","subject pair":"1"} for r in ("x","y")}
        with self.assertRaises(ValueError):summarize(m,{"x":{},"y":{}})
if __name__=="__main__":unittest.main()
