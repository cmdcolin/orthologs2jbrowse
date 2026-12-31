"""Input that used to write a wrong or empty table and exit 0."""
import contextlib
import io
import os
import sys
import tempfile
import unittest
from unittest import mock

from orthologs2jbrowse import compara, mcscanx, odp, orthofinder, symbols

try:
    from orthologs2jbrowse import kaks
except ImportError:
    kaks = None


class BadInput(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def path(self, *parts):
        return os.path.join(self.dir, *parts)

    def write(self, name, text):
        with open(self.path(name), "w") as fh:
            fh.write(text)
        return self.path(name)

    def read(self, *parts):
        with open(self.path(*parts)) as fh:
            return fh.read().splitlines()

    def run_main(self, module, *argv):
        """(exit message or None, stdout, stderr)"""
        out, err, failed = io.StringIO(), io.StringIO(), None
        with mock.patch.object(sys, "argv", ["orthologs2jbrowse", *argv]), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                module.main()
            except SystemExit as e:
                failed = str(e.code)
        return failed, out.getvalue().strip(), err.getvalue()

    def gff3(self, name, attrs):
        return self.write(name, f"1\tx\tgene\t1\t100\t.\t+\t.\t{attrs}\n")

    def test_symbols_reads_ensembl_biotype_and_creates_bed_dir(self):
        a = self.gff3("a.gff3", "ID=gene:E1;Name=ABC;biotype=protein_coding")
        b = self.gff3("b.gff3", "ID=gene-Abc;Name=Abc;gene_biotype=protein_coding")
        failed, _, _ = self.run_main(
            symbols, "--anchor", "a", "-o", self.path("o.blocks"),
            "--bed-dir", self.path("new", "beds"), f"a={a}", f"b={b}")
        self.assertIsNone(failed)
        self.assertEqual(self.read("o.blocks"), ["ABC\tAbc"])
        self.assertEqual(self.read("new", "beds", "a.bed"), ["1\t0\t100\tABC\t0\t+"])

    def test_symbols_stops_on_a_genome_with_no_genes(self):
        a = self.gff3("a.gff3", "ID=1;Name=ABC;biotype=lncRNA")
        failed, _, err = self.run_main(
            symbols, "--anchor", "a", "-o", self.path("o.blocks"),
            "--bed-dir", self.dir, f"a={a}")
        self.assertEqual(failed, "2")
        self.assertIn("no gene of biotype 'protein_coding'", err)
        self.assertFalse(os.path.exists(self.path("o.blocks")))

    def test_odp_rejects_chrom_for_an_unknown_species(self):
        rbh = self.write("t.rbh", "A_gene\tA_scaf\tA_pos\tB_gene\tB_scaf\tB_pos\n"
                                  "a1\ts1\t10\tb1\tt1\t20\n")
        chrom = self.write("A.chrom", "a1\ts1\t+\t5\t50\n")
        failed, _, _ = self.run_main(
            odp, rbh, "-o", self.path("o.blocks"), "--bed-dir", self.dir,
            "--chrom", f"AA={chrom}", "--attributes")
        self.assertIn("'AA' is not one of the species", failed)
        self.assertFalse(os.path.exists(self.path("o.blocks")))

    def test_orthofinder_keeps_versioned_columns_apart(self):
        names = orthofinder.column_names
        header = ["B73.v4", "B73.v5", "rice.pep"]
        self.assertEqual(names(header, {}), ["B73.v4", "B73.v5", "rice"])
        self.assertEqual(names(header, {"B73.v4": "old"}), ["old", "B73", "rice"])

        table = self.write("og.tsv", "Orthogroup\tB73.v4\tB73.v5\nOG0\ta1\tb1\n")
        beds = [self.write(f"{g}.bed", f"1\t0\t9\t{g}\n") for g in ("a1", "b1")]
        failed, out, _ = self.run_main(
            orthofinder, table, "-o", self.path("o.blocks"),
            "--bed", f"B73.v5={beds[1]}", "--bed", f"B73.v4={beds[0]}")
        self.assertIsNone(failed)
        self.assertEqual((out, self.read("o.blocks")), ("B73.v5 B73.v4", ["b1\ta1"]))

        failed, _, _ = self.run_main(
            orthofinder, table, "-o", self.path("dup.blocks"),
            "--assembly", "B73.v4=x", "--assembly", "B73.v5=x")
        self.assertIn("two columns have one assembly name", failed)

    def mcscanx(self, *extra, sep="\t", ids=("g", "p")):
        gff = self.write("x.gff", "vv1\tg1\t100\t200\nvv1\tg2\t300\t400\n"
                                  "pp1\tp1\t100\t200\npp1\tp2\t300\t400\n")
        a, b = ids
        coll = self.write("x.collinearity", "## Alignment 0: N=2 vv1&pp1 plus\n" + "".join(
            sep.join([f"  0-  {i}:", f"{a}{i + 1}", f"{b}{i + 1}", "  1e-30"]) + "\n"
            for i in range(2)))
        return self.run_main(mcscanx, "--gff", gff, "--collinearity", coll,
                             "--species", "vv=grape", "--species", "pp=peach",
                             "--outdir", self.path("out"), *extra)

    def test_mcscanx_reads_pairs_separated_by_spaces(self):
        for sep in "\t", " ":
            with self.subTest(sep=sep):
                self.assertIsNone(self.mcscanx(sep=sep)[0])
                self.assertEqual(self.read("out", "grape.peach.anchors"),
                                 ["###", "g1\tp1\t30", "g2\tp2\t30"])

    def test_mcscanx_stops_when_no_gene_id_matches(self):
        failed, _, _ = self.mcscanx(ids=("zz", "yy"))
        self.assertIn("none of the gene ids", failed)
        self.assertFalse(os.path.exists(self.path("out")))

    def test_mcscanx_paf_lengths(self):
        paf = self.path("o.paf")
        good = self.write("good.sizes", "1\t5000\n")
        bad = self.write("bad.sizes", "chr1\t5000\n")
        failed, _, _ = self.mcscanx("--paf", paf, "--chrom-sizes", f"grape={good}",
                                    "--chrom-sizes", f"peach={bad}")
        self.assertIn("peach: no refName written to the BED, such as '1'", failed)
        self.assertFalse(os.path.exists(paf))

        failed, _, err = self.mcscanx("--paf", paf, "--chrom-sizes", f"grape={good}")
        self.assertIsNone(failed)
        self.assertIn("1 PAF sequences have length 0, in no --chrom-sizes: peach#1#1", err)
        row = self.read("o.paf")[0].split("\t")
        self.assertEqual((row[1], row[6]), ("5000", "0"))

    def test_mcscanx_paf_keeps_blocks_off_a_chrom_sizes_cut_to_the_main_chromosomes(self):
        gff = self.write("cut.gff", "vv1\tg1\t100\t200\nvvUn\tg2\t300\t400\npp1\tp1\t100\t200\n")
        coll = self.write("cut.collinearity", "".join(
            f"## Alignment {i}: N=1 vv&pp plus\n  {i}-  0:\tg{i + 1}\tp1\t  1e-30\n" for i in (0, 1)))
        sizes = self.write("cut.sizes", "1\t5000\n")
        failed, _, err = self.run_main(
            mcscanx, "--gff", gff, "--collinearity", coll, "--species", "vv=grape",
            "--species", "pp=peach", "--outdir", self.dir, "--paf", self.path("cut.paf"),
            "--chrom-sizes", f"grape={sizes}", "--chrom-sizes", f"peach={sizes}")
        self.assertIsNone(failed)
        self.assertEqual([r.split("\t")[:2] for r in self.read("cut.paf")],
                         [["grape#1#1", "5000"], ["grape#1#Un", "0"]])
        self.assertIn("1 PAF sequences have length 0, in no --chrom-sizes: grape#1#Un", err)

    def test_a_genome_given_twice_is_not_dropped(self):
        failed, _, _ = self.mcscanx("--species", "vv=cacao")
        self.assertIn("--species is given twice", failed)

        a = self.gff3("a.gff3", "ID=1;Name=ABC;biotype=protein_coding")
        failed, _, err = self.run_main(
            symbols, "--anchor", "a", "-o", self.path("o.blocks"),
            "--bed-dir", self.dir, f"a={a}", f"b={a}", f"b={a}")
        self.assertEqual(failed, "2")
        self.assertIn("b= is given twice", err)

    def test_compara_stops_on_a_species_the_file_lacks(self):
        row = dict.fromkeys(compara.NEEDED, "NULL")
        row.update(gene_stable_id="E1", species="homo_sapiens",
                   homology_type="ortholog_one2one", homology_gene_stable_id="M1",
                   homology_species="mus_musculus")
        table = self.write("c.tsv", "\t".join(row) + "\n" + "\t".join(row.values()) + "\n")
        argv = [table, "--reference", "homo_sapiens=human", "--species",
                "mus_musculus=mouse", "--outdir", self.path("out")]
        failed, _, _ = self.run_main(compara, *argv, "--species", "ratus_norvegicus=rat")
        self.assertIn("no homo_sapiens homology with ratus_norvegicus", failed)
        self.assertEqual(os.listdir(self.path("out")), [])
        self.assertIsNone(self.run_main(compara, *argv)[0])
        self.assertEqual(os.listdir(self.path("out")), ["human.mouse.blocks"])

    @unittest.skipIf(kaks is None, "kaks needs Biopython")
    def test_kaks_leaves_out_an_ambiguous_codon_and_keeps_the_pair(self):
        a = "ATGGCTGGTCTTAAACCGGAATTCTAA"
        b = "ATGGCAGGTCTAAAACCGGAGTTCTAA"
        aligned = kaks.codon_align(a, b[:12] + "NNN" + b[15:], kaks.PairwiseAligner())
        self.assertEqual(aligned, (a[:12] + a[15:24], b[:12] + b[15:24]))

        fa = self.write("c.fa", f">a\n{a}\n>n\n{b[:12]}NNN{b[15:]}\n>u\n{b.replace('T', 'U')}\n")
        pairs = self.write("p.tsv", "a\tn\na\tu\n")
        failed, _, err = self.run_main(kaks, pairs, fa, "-o", self.path("k.tsv"),
                                       "--key", "record", "-j", "1", "--max-ds", "9")
        self.assertIsNone(failed)
        self.assertIn("0 could not support a codon alignment", err)


if __name__ == "__main__":
    unittest.main()
