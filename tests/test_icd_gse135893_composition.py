import unittest
from icd_gse135893_composition import aggregate

def row(c,s,d,lib,p,t):
    return {"":c,"Sample_Name":s,"Diagnosis":d,"orig.ident":lib,"population":p,"celltype":t}

class CompositionTest(unittest.TestCase):
    def test_sample_not_cell_weighted(self):
        r=[row("1","a","IPF","l1","Epithelial","KRT5-/KRT17+"),
           row("2","b","IPF","l2","Epithelial","AT2"),
           row("3","b","IPF","l3","Epithelial","AT2")]
        z=aggregate(r)
        self.assertEqual(z["sample_name_keys"],2)
        self.assertEqual(z["orig_ident_keys"],3)
        self.assertEqual(z["groups"]["IPF"]["target_cell_labels"]["KRT5-/KRT17+"]["median_within_parent_percent"],50)
        self.assertFalse(z["donor_independence_verified"])
    def test_duplicate_or_conflicting_diagnosis(self):
        r=row("1","a","IPF","l","Epithelial","AT2")
        with self.assertRaises(ValueError):aggregate([r,r])
        with self.assertRaises(ValueError):aggregate([r,row("2","a","Control","l","Epithelial","AT2")])
if __name__=="__main__":unittest.main()
