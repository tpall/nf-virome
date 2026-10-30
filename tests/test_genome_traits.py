"""Tests for bin/genome_traits.py and bin/select_genomes.py.

Fixtures in tests/fixtures are the real outputs of `-profile test` (phiX174, T7, lambda) run
against real databases (geNomad db 1.9, CheckV db 1.5, Pharokka db 1.8, Rfam 15.1) on
2026-10-30. Run: python -m unittest discover -s tests
"""
import csv
import gzip
import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIX = ROOT / "tests" / "fixtures"
PHAGES = ROOT / "assets" / "test" / "phages.fna"
PHIX, T7, LAMBDA = "NC_001422.1", "NC_001604.1", "NC_001416.1"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_traits(tmp, **extra):
    args = [sys.executable, str(ROOT / "bin" / "genome_traits.py"),
            "--fasta", str(PHAGES),
            "--genomad-summary", str(FIX / "catalog_virus_summary.tsv"),
            "--genomad-genes", str(FIX / "catalog_virus_genes.tsv"),
            "--checkv", str(FIX / "quality_summary.tsv"),
            "--id-map", str(FIX / "id_map.tsv"),
            "--prefix", "catalog"]
    for k, v in extra.items():
        args += ["--" + k.replace("_", "-"), str(v)]
    subprocess.run(args, cwd=tmp, check=True, capture_output=True, text=True)
    return {r["id"]: r for r in read_tsv(pathlib.Path(tmp) / "catalog_traits.tsv")}


class TestGenomeTraits(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.rows = run_traits(cls.tmp.name, pharokka_gff=FIX / "catalog.gff",
                              rfam=FIX / "rfam.tbl.gz", transterm=FIX / "terminators.tt")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_matches_pipeline_output(self):
        """The script reproduces the table the pipeline wrote for these inputs."""
        expected = {r["id"]: r for r in read_tsv(FIX / "expected_traits.tsv")}
        self.assertEqual(self.rows, expected)

    def test_known_biology(self):
        r = self.rows
        self.assertEqual(r[T7]["topology"], "DTR")                  # T7 has 160 bp terminal repeats
        self.assertEqual(r[T7]["switch_per10kb"], "0")              # all T7 genes on one strand
        self.assertEqual(r[PHIX]["switch_per10kb"], "0")
        self.assertGreater(float(r[LAMBDA]["switch_per10kb"]), 0)
        self.assertEqual(r[LAMBDA]["phrog_integration_and_excision"], "1")  # lambda integrase
        self.assertEqual(r[T7]["phrog_integration_and_excision"], "0")      # T7 is virulent
        self.assertTrue(all(x["recoded"] == "False" for x in r.values()))
        self.assertEqual(int(r[PHIX]["length"]), 5386)

    def test_terminators_add_up(self):
        with open(FIX / "terminators.tt") as fh:
            n = sum(1 for line in fh if line.lstrip().startswith("TERM "))
        self.assertEqual(sum(int(x["n_terminators"]) for x in self.rows.values()), n)

    def test_rfam_hits_parse_description(self):
        """Infernal 1.1.5 --fmt 2 has 28 fixed columns before the description."""
        hits = read_tsv(pathlib.Path(self.tmp.name) / "catalog_rfam_hits.tsv")
        self.assertEqual(hits, read_tsv(FIX / "expected_rfam_hits.tsv"))
        self.assertIn("Lambda phage CIII thermoregulator element", {h["description"] for h in hits})
        self.assertEqual(self.rows[LAMBDA]["rfam_other"], "2")

    def test_without_annotations(self):
        """Without Pharokka/Rfam/TransTermHP the geNomad/CheckV traits are still reported."""
        with tempfile.TemporaryDirectory() as tmp:
            rows = run_traits(tmp)
        self.assertEqual(rows[T7]["topology"], "DTR")
        self.assertNotIn("n_trna", rows[T7])
        self.assertNotIn("n_terminators", rows[T7])


class TestParsers(unittest.TestCase):
    def setUp(self):
        sys.path.insert(0, str(ROOT / "bin"))
        import genome_traits
        self.gt = genome_traits

    def test_provirus_suffix_maps_back(self):
        ids = {"S1_k141_9", "S2_k141_5|provirus_10_900"}
        self.assertEqual(self.gt.catalogue_id("S1_k141_9|provirus_3_400", ids), "S1_k141_9")
        self.assertEqual(self.gt.catalogue_id("S2_k141_5|provirus_10_900", ids), "S2_k141_5|provirus_10_900")
        self.assertIsNone(self.gt.catalogue_id("other", ids))

    def test_gene_architecture(self):
        # genes 1-100 (+), 90-200 (+, overlaps), 301-400 (-): coded 300 bp, gaps 0 and 100
        a = self.gt.gene_architecture([(1, 100, 1, True), (90, 200, 1, False), (301, 400, -1, True)], 1000)
        self.assertAlmostEqual(a["coding_density"], 0.3)
        self.assertEqual(a["spacer_bp_median"], 50)
        self.assertAlmostEqual(a["switch_per10kb"], 10.0)
        self.assertAlmostEqual(a["rbs_frac"], 2 / 3)

    def test_rfam_class(self):
        self.assertEqual(self.gt.rfam_class("SAM riboswitch (S box leader)"), "riboswitch")
        self.assertEqual(self.gt.rfam_class("Group I catalytic intron"), "intron")
        self.assertEqual(self.gt.rfam_class("tRNA"), "trna_like")
        self.assertEqual(self.gt.rfam_class("Lambda phage CIII thermoregulator element"), "other")


class TestSelectGenomes(unittest.TestCase):
    def run_select(self, keep):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        r = subprocess.run([sys.executable, str(ROOT / "bin" / "select_genomes.py"), str(PHAGES),
                            str(FIX / "quality_summary.tsv"), keep],
                           cwd=tmp.name, capture_output=True, text=True)
        return r, pathlib.Path(tmp.name)

    def test_quality_filter_and_rename(self):
        r, d = self.run_select("Complete")
        self.assertEqual(r.returncode, 0)
        self.assertEqual(read_tsv(d / "id_map.tsv"), [{"gs_id": "gs00001", "original_id": T7}])
        self.assertEqual((d / "selected.fna").read_text().count(">"), 1)

    def test_all(self):
        r, d = self.run_select("all")
        self.assertEqual([x["original_id"] for x in read_tsv(d / "id_map.tsv")], [PHIX, T7, LAMBDA])

    def test_nothing_selected_fails(self):
        r, _ = self.run_select("Low-quality")
        self.assertNotEqual(r.returncode, 0)


if __name__ == "__main__":
    unittest.main()
