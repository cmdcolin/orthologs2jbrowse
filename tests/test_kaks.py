import os
import tempfile
import unittest

try:
    from orthologs2jbrowse import kaks
except (ImportError, SystemExit):
    kaks = None


@unittest.skipIf(kaks is None, "kaks needs Biopython")
class Kaks(unittest.TestCase):
    def test_soft_masked_cds_measures_as_its_uppercase(self):
        a = "ATGGCTGGTCTTAAACCGGAATTCTAA"
        b = "ATGGCAGGTCTAAAACCGGAGTTCTAA"
        rates = []
        for seqs in ((a, b), (a[:9] + a[9:18].lower() + a[18:], b.lower())):
            with tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "cds.fa")
                with open(path, "w") as out:
                    out.write(">a\n%s\n>b\n%s\n" % seqs)
                cds = kaks.read_cds(path, key="record")
            aligned = kaks.codon_align(cds["a"], cds["b"], kaks.PairwiseAligner())
            codons = [[s[i:i + 3] for i in range(0, len(s), 3)] for s in aligned]
            rates.append(kaks.ng86(*codons))
        self.assertGreater(rates[0][0] + rates[0][1], 0)
        self.assertEqual(rates[0], rates[1])


if __name__ == "__main__":
    unittest.main()
