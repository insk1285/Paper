import unittest
import deep5, deep5_validate as v


class ValidateTests(unittest.TestCase):
    def test_every_method_has_a_pubmed_query(self):
        self.assertTrue(set(deep5.METHODS) <= set(v.PUBMED_METHOD))

    def test_judge(self):
        # 244 SGLT2 cost papers in 400 is no hole; 2 in 400 vs 10% elsewhere is
        self.assertFalse(v.judge(400, 244, [(1000, 100)])[1])
        self.assertTrue(v.judge(400, 2, [(1000, 100), (500, 50)])[1])

    def test_row_query(self):
        self.assertEqual(v.row_query("OA", "surgery", "subheading"), '("Osteoarthritis/surgery"[mh])')
        self.assertEqual(v.row_query("OA", "Chondrocytes", "context"), '"Chondrocytes"[mh]')


if __name__ == "__main__":
    unittest.main()
