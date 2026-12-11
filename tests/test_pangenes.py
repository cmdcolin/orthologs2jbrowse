import contextlib
import io
import os
import tempfile
import unittest

from orthologs2jbrowse import pangenes as pg

GFFS = {
    "col": [
        "##gff-version 3",
        "c_Chr1\tx\tgene\t101\t200\t.\t+\t.\tID=g1;Name=AT1G01010",
        "c_Chr1\tx\tmRNA\t101\t200\t.\t+\t.\tID=g1.c;Parent=g1",
        "c_Chr1\tx\tgene\t301\t400\t.\t-\t.\tID=g2",
        "c_Chr1\tx\tgene\t501\t600\t.\t+\t.\tID=g4",
    ],
    "ler": [
        "l_Chr1\tx\tgene\t111\t210\t.\t+\t.\tID=g1",
        "l_Chr1\tx\tgene\t701\t800\t.\t+\t.\tID=g3",
    ],
    "cvi": [
        "v_Chr1\tx\tgene\t121\t220\t.\t+\t.\tID=g1;",
        "v_Chr1\tx\tgene\t321\t420\t.\t-\t.\tID=g2",
        "v_Chr1\tx\tgene\t601\t700\t.\t+\t.\tID=g3",
    ],
}


class Pangenes(unittest.TestCase):
    def run_main(self, tmp):
        paths = []
        for name, lines in GFFS.items():
            path = os.path.join(tmp, f"{name}.gff3")
            with open(path, "w") as fh:
                fh.write("\n".join(lines) + "\n")
            paths.append(f"{name}={path}")
        pg.main(["--anchor", "col", "-o", os.path.join(tmp, "pan.blocks"),
                 "--out-dir", tmp, *paths])

    def read(self, tmp, name):
        with open(os.path.join(tmp, name)) as fh:
            return [line.rstrip("\n").split("\t") for line in fh]

    def write(self, tmp, name, lines):
        path = os.path.join(tmp, f"{name}.gff3")
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        return path

    def refused(self, argv):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as raised:
            pg.main(argv)
        self.assertEqual(raised.exception.code, 2)
        return err.getvalue()

    def test_bad_arguments_stop_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            col = self.write(tmp, "col", GFFS["col"])
            out = os.path.join(tmp, "pan.blocks")
            with self.subTest("an argument without ="):
                self.assertIn("NAME=GFF3", self.refused(["--anchor", "col", "-o", out, col]))
            with self.subTest("a NAME given twice"):
                self.assertIn("given twice", self.refused(
                    ["--anchor", "col", "-o", out, f"col={col}", f"col={col}"]))
            with self.subTest("a GFF3 that does not exist"):
                self.assertIn("no such file", self.refused(
                    ["--anchor", "col", "-o", out, f"col={col}", "ler=nope.gff3"]))

    def test_a_genome_with_no_gff_warns_and_is_left_out(self):
        with tempfile.TemporaryDirectory() as tmp:
            col = self.write(tmp, "col", GFFS["col"])
            cvi = self.write(tmp, "cvi", GFFS["cvi"])
            err = io.StringIO()
            with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
                pg.main(["--anchor", "col", "-o", os.path.join(tmp, "pan.blocks"),
                         "--out-dir", tmp, f"col={col}", "ler=", f"cvi={cvi}"])
            self.assertIn("ler= names no GFF3", err.getvalue())
            self.assertFalse(os.path.exists(os.path.join(tmp, "ler.bed")))
            self.assertEqual(self.read(tmp, "pan.blocks")[0], ["g1", "g1", "2", "core"])

    def test_an_id_at_two_loci_of_one_genome_stops_the_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            col = self.write(tmp, "col", [*GFFS["col"], "c_Chr2\tx\tgene\t11\t90\t.\t+\t.\tID=g1"])
            ler = self.write(tmp, "ler", GFFS["ler"])
            msg = self.refused(["--anchor", "col", "-o", os.path.join(tmp, "pan.blocks"),
                                "--out-dir", tmp, f"col={col}", f"ler={ler}"])
            self.assertIn("g1 at c_Chr1:101-200, c_Chr2:11-90", msg)

    def test_a_key_is_matched_literally(self):
        with tempfile.TemporaryDirectory() as tmp:
            col = self.write(tmp, "col", ["c_Chr1\tx\tgene\t101\t200\t.\t+\t.\tgene_id=wrong;gene.id=g1"])
            ler = self.write(tmp, "ler", ["l_Chr1\tx\tgene\t111\t210\t.\t+\t.\tgene.id=g1;gene_id=other"])
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                pg.main(["--anchor", "col", "--key", "gene.id", "-o", os.path.join(tmp, "pan.blocks"),
                         "--out-dir", tmp, f"col={col}", f"ler={ler}"])
            self.assertEqual(self.read(tmp, "pan.blocks"), [["g1", "g1", "2", "core"]])

    def test_classes_by_genome_count(self):
        self.assertEqual([pg.pangene_class(n, 3) for n in (3, 2, 1)],
                         ["core", "dispensable", "private"])

    def test_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.run_main(tmp)
            with self.subTest("blocks: anchor genes first, a private gene links nothing"):
                self.assertEqual(self.read(tmp, "pan.blocks"), [
                    ["g1", "g1", "g1", "3", "core"],
                    ["g2", ".", "g2", "2", "dispensable"],
                    [".", "g3", "g3", "2", "dispensable"],
                ])
            with self.subTest("bed places each genome's genes 0-based"):
                self.assertEqual(self.read(tmp, "cvi.bed")[0],
                                 ["v_Chr1", "120", "220", "g1", "0", "+"])
            pav = self.read(tmp, "pan.pav.bed")
            with self.subTest("pav: a header, then a line per anchor gene per genome"):
                self.assertEqual(pav[0][0], "#chrom")
                self.assertEqual(len(pav), 1 + 3 * 3)
            with self.subTest("pav: absent where the genome lacks the id"):
                self.assertEqual([r[6:8] for r in pav[4:7]],
                                 [["col", "present"], ["ler", "absent"], ["cvi", "present"]])
            gff = self.read(tmp, "ler.pangenes.gff3")
            with self.subTest("gff3: class added to the gene's attributes"):
                self.assertEqual(gff[1][8], "ID=g3;presence=2;pangene=dispensable")
            col = self.read(tmp, "col.pangenes.gff3")
            with self.subTest("gff3: other lines kept as written"):
                self.assertEqual(col[0], ["##gff-version 3"])
                self.assertEqual(col[2][8], "ID=g1.c;Parent=g1")
                self.assertEqual(col[4][8], "ID=g4;presence=1;pangene=private")


if __name__ == "__main__":
    unittest.main()
